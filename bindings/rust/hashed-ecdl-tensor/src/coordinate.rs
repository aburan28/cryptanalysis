//! Exhaustive coordinate-input controls for the original hashed-tensor reduction.

use crate::arithmetic::Seeded;
use crate::contraction::Counter;
use crate::curve::{Curve, Point};
use crate::reduction::{self, Certificate, Config};
use crate::{BigUint, Error, Limits, Meter, Result};
use num_traits::{One, ToPrimitive};
use std::collections::BTreeSet;

/// One target generated and solved by the coordinate evaluator.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CoordinateRow {
    /// Zero-based position in the exhaustive target sequence.
    pub target_index: usize,
    /// Evaluator-only expected scalar, encoded as a decimal string.
    pub expected_scalar: String,
    /// Coordinate point supplied to the solver.
    pub target: Point,
    /// Complete solver certificate, retained even when separate replay fails.
    pub certificate: Option<Certificate>,
    /// Certificate scalar as a decimal string, when a certificate was returned.
    pub recovered_scalar: Option<String>,
    /// Solver failure, including resource exhaustion.
    pub solve_error: Option<String>,
    /// Separate certificate replay or expected-scalar mismatch.
    pub verification_error: Option<String>,
    /// True only after separate replay and expected-scalar agreement.
    pub verified: bool,
    /// Work charged to the original tensor solver.
    pub charged_steps: u64,
    /// Work charged to separate certificate replay.
    pub replay_steps: u64,
    /// Fixture-construction work, outside the solver interval.
    pub target_generation_steps: u64,
    /// Last actual tensor backend used by this call.
    pub backend: Option<String>,
    /// Public contraction calls.
    pub contractions: u64,
    /// Recursive tensor calls entered.
    pub recursive_calls: u64,
    /// Direct ring/Boolean assignments visited.
    pub edge_assignments: u64,
    /// Functional program assignments visited.
    pub functional_assignments: u64,
    /// Functional witness searches.
    pub witness_searches: u64,
    /// Algebraic relation rows in the returned certificate.
    pub relation_count: usize,
}
json_record!(
    CoordinateRow,
    required {
        target_index,
        expected_scalar,
        target,
        certificate,
        recovered_scalar,
        solve_error,
        verification_error,
        verified,
        charged_steps,
        replay_steps,
        target_generation_steps,
        backend,
        contractions,
        recursive_calls,
        edge_assignments,
        functional_assignments,
        witness_searches,
        relation_count
    },
    optional {}
);

/// Complete outcome of an exhaustive coordinate-only tensor control.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CoordinateReport {
    /// Versioned report schema.
    pub schema: String,
    /// Certified prime subgroup order as a decimal string.
    pub subgroup_order: String,
    /// Solver seed reused for each target as a repeatability control.
    pub seed: u64,
    /// Independent certificate-replay seed.
    pub replay_seed: u64,
    /// Maximum subgroup size admitted by the caller.
    pub target_limit: usize,
    /// Required number of nonidentity targets.
    pub expected_targets: usize,
    /// Number of coordinate targets actually attempted.
    pub targets_evaluated: usize,
    /// Number of independently replayed expected recoveries.
    pub verified_recoveries: usize,
    /// Number of solver calls returning an error.
    pub error_calls: usize,
    /// Number of returned certificates failing separate replay or scalar agreement.
    pub verification_failures: usize,
    /// Number of returned certificates, including replay failures.
    pub certificate_count: usize,
    /// True only for a complete, error-free, independently replayed panel.
    pub all_verified: bool,
    /// True only when every required target has a verified certificate.
    pub work_complete: bool,
    /// Aggregate original-solver work.
    pub total_charged_steps: u64,
    /// Aggregate separate replay work.
    pub total_replay_steps: u64,
    /// Aggregate fixture-construction work.
    pub total_target_generation_steps: u64,
    /// Aggregate public contraction calls.
    pub total_contractions: u64,
    /// Aggregate recursive calls.
    pub total_recursive_calls: u64,
    /// Aggregate direct edge assignments.
    pub total_edge_assignments: u64,
    /// Aggregate functional input assignments.
    pub total_functional_assignments: u64,
    /// Aggregate functional witness searches.
    pub total_witness_searches: u64,
    /// Aggregate certificate relation rows.
    pub total_relations: u64,
    /// Actual backends observed in deterministic order.
    pub backends: BTreeSet<String>,
    /// Every target outcome, including failures.
    pub rows: Vec<CoordinateRow>,
    /// Exact interpretation boundary for this report.
    pub scope: String,
}
json_record!(
    CoordinateReport,
    required {
        schema,
        subgroup_order,
        seed,
        replay_seed,
        target_limit,
        expected_targets,
        targets_evaluated,
        verified_recoveries,
        error_calls,
        verification_failures,
        certificate_count,
        all_verified,
        work_complete,
        total_charged_steps,
        total_replay_steps,
        total_target_generation_steps,
        total_contractions,
        total_recursive_calls,
        total_edge_assignments,
        total_functional_assignments,
        total_witness_searches,
        total_relations,
        backends,
        rows,
        scope
    },
    optional {}
);

fn total(rows: &[CoordinateRow], value: impl Fn(&CoordinateRow) -> u64) -> Result<u64> {
    rows.iter().try_fold(0u64, |sum, row| {
        sum.checked_add(value(row))
            .ok_or_else(|| Error::Limit("coordinate report aggregate overflow".into()))
    })
}

/// Generate every nonidentity subgroup point and solve it through the original
/// tensor reduction. Expected scalars remain evaluator metadata.
pub fn evaluate_coordinate_control(
    curve: &Curve,
    config: &Config,
    limits: &Limits,
    seed: u64,
    target_limit: usize,
) -> Result<CoordinateReport> {
    let expected_targets = (curve.order() - BigUint::one())
        .to_usize()
        .ok_or_else(|| Error::Limit("coordinate target count exceeds machine index".into()))?;
    if expected_targets > target_limit {
        return Err(Error::Limit("coordinate target limit".into()));
    }
    let replay_seed = seed ^ 0xA5A5_A5A5_A5A5_A5A5;
    let mut rows = Vec::with_capacity(expected_targets);
    for target_index in 0..expected_targets {
        let scalar = BigUint::from(target_index + 1);
        let mut generation_meter = Meter::new(Limits::default());
        let target = curve.mul(curve.generator(), &scalar, &mut generation_meter)?;
        if target == Point::Infinity || rows.iter().any(|row: &CoordinateRow| row.target == target)
        {
            return Err(Error::Integrity(
                "coordinate target generation produced a duplicate or identity point".into(),
            ));
        }
        let mut meter = Meter::new(limits.clone());
        let mut counter = Counter::default();
        let result = reduction::solve(
            curve,
            &target,
            config,
            &mut Seeded(seed),
            &mut counter,
            &mut meter,
        );
        let statistics = counter.statistics.clone();
        let mut row = CoordinateRow {
            target_index,
            expected_scalar: scalar.to_string(),
            target,
            certificate: None,
            recovered_scalar: None,
            solve_error: None,
            verification_error: None,
            verified: false,
            charged_steps: meter.used,
            replay_steps: 0,
            target_generation_steps: generation_meter.used,
            backend: statistics
                .last_backend
                .map(|backend| format!("{backend:?}")),
            contractions: statistics.contractions,
            recursive_calls: statistics.recursive_calls,
            edge_assignments: statistics.edge_assignments,
            functional_assignments: statistics.functional_assignments,
            witness_searches: statistics.witness_searches,
            relation_count: 0,
        };
        match result {
            Err(error) => row.solve_error = Some(error.to_string()),
            Ok(certificate) => {
                row.relation_count = certificate.relations.len();
                row.recovered_scalar = Some(certificate.scalar.to_string());
                let mut replay_meter = Meter::new(limits.clone());
                let replay = reduction::verify_with_rng(
                    curve,
                    &row.target,
                    &certificate,
                    &mut Seeded(replay_seed),
                    &mut replay_meter,
                );
                row.replay_steps = replay_meter.used;
                row.verification_error = match replay {
                    Err(error) => Some(error.to_string()),
                    Ok(()) if certificate.scalar != scalar => {
                        Some("certificate scalar differs from evaluator metadata".into())
                    }
                    Ok(()) => None,
                };
                row.verified = row.verification_error.is_none();
                row.certificate = Some(certificate);
            }
        }
        rows.push(row);
    }
    let targets_evaluated = rows.len();
    let verified_recoveries = rows.iter().filter(|row| row.verified).count();
    let error_calls = rows.iter().filter(|row| row.solve_error.is_some()).count();
    let verification_failures = rows
        .iter()
        .filter(|row| row.verification_error.is_some())
        .count();
    let certificate_count = rows.iter().filter(|row| row.certificate.is_some()).count();
    let all_verified = targets_evaluated == expected_targets
        && verified_recoveries == expected_targets
        && error_calls == 0
        && verification_failures == 0;
    let total_relations = rows.iter().try_fold(0u64, |sum, row| {
        let count = u64::try_from(row.relation_count)
            .map_err(|_| Error::Limit("coordinate relation count overflow".into()))?;
        sum.checked_add(count)
            .ok_or_else(|| Error::Limit("coordinate relation aggregate overflow".into()))
    })?;
    Ok(CoordinateReport {
        schema: "hashed-ecdl-coordinate-control/v1".into(),
        subgroup_order: curve.order().to_string(),
        seed,
        replay_seed,
        target_limit,
        expected_targets,
        targets_evaluated,
        verified_recoveries,
        error_calls,
        verification_failures,
        certificate_count,
        all_verified,
        work_complete: all_verified,
        total_charged_steps: total(&rows, |row| row.charged_steps)?,
        total_replay_steps: total(&rows, |row| row.replay_steps)?,
        total_target_generation_steps: total(&rows, |row| row.target_generation_steps)?,
        total_contractions: total(&rows, |row| row.contractions)?,
        total_recursive_calls: total(&rows, |row| row.recursive_calls)?,
        total_edge_assignments: total(&rows, |row| row.edge_assignments)?,
        total_functional_assignments: total(&rows, |row| row.functional_assignments)?,
        total_witness_searches: total(&rows, |row| row.witness_searches)?,
        total_relations,
        backends: rows.iter().filter_map(|row| row.backend.clone()).collect(),
        rows,
        scope: "finite coordinate-only machinery control; no asymptotic or performance validation"
            .into(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn curve() -> Curve {
        let mut meter = Meter::new(Limits {
            steps: 2_000_000_000,
            ..Limits::default()
        });
        Curve::new(
            5u8.into(),
            2u8.into(),
            1u8.into(),
            7u8.into(),
            Point::Affine {
                x: 0u8.into(),
                y: 1u8.into(),
            },
            &mut meter,
        )
        .unwrap()
    }

    fn limits() -> Limits {
        Limits {
            steps: 2_000_000_000,
            vector: 2_000_000,
            bits: 1_000_000,
        }
    }

    #[test]
    fn tensor_coordinate_control_visits_and_replays_every_nonidentity_target() {
        let report = evaluate_coordinate_control(
            &curve(),
            &Config {
                trials: 16,
                ..Config::default()
            },
            &limits(),
            1,
            6,
        )
        .unwrap();
        assert_eq!(report.expected_targets, 6);
        assert_eq!(report.targets_evaluated, 6);
        assert_eq!(report.verified_recoveries, 6);
        assert_eq!(report.error_calls, 0);
        assert_eq!(report.verification_failures, 0);
        assert!(report.all_verified && report.work_complete);
        assert_eq!(
            report
                .rows
                .iter()
                .map(|row| row.expected_scalar.as_str())
                .collect::<Vec<_>>(),
            ["1", "2", "3", "4", "5", "6"]
        );
        assert!(report.rows.iter().all(|row| row.replay_steps > 0));
        assert_eq!(
            report
                .rows
                .iter()
                .map(|row| &row.target)
                .collect::<BTreeSet<_>>()
                .len(),
            6
        );
        let encoded = serde_json::to_vec(&report).unwrap();
        let restored: CoordinateReport = serde_json::from_slice(&encoded).unwrap();
        assert_eq!(restored, report);
    }

    #[test]
    fn tensor_coordinate_control_retains_all_solver_errors_and_enforces_target_cap() {
        let curve = curve();
        let report = evaluate_coordinate_control(
            &curve,
            &Config::default(),
            &Limits {
                steps: 0,
                ..limits()
            },
            1,
            6,
        )
        .unwrap();
        assert_eq!(report.targets_evaluated, 6);
        assert_eq!(report.error_calls, 6);
        assert_eq!(report.verified_recoveries, 0);
        assert_eq!(report.certificate_count, 0);
        assert!(!report.all_verified && !report.work_complete);
        assert!(report.rows.iter().all(|row| row.solve_error.is_some()));
        assert!(matches!(
            evaluate_coordinate_control(&curve, &Config::default(), &limits(), 1, 5),
            Err(Error::Limit(_))
        ));
    }
}
