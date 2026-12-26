//! Logarithmic-index Shipsey blocks and Lauter--Stange periodic EDS values.

use super::{
    eds_values, run_torsion_miller_gauge, Ring, TorsionMillerConfig, TorsionMillerReport, Work,
};
use num_bigint::BigUint;
use num_integer::Integer;
use num_traits::{One, ToPrimitive, Zero};
use serde::Serialize;

#[derive(Clone, Debug)]
struct EdsBlock {
    center: BigUint,
    terms: [BigUint; 8],
}

impl EdsBlock {
    fn get(&self, ring: &Ring, index: &BigUint) -> Result<BigUint, String> {
        let offset = if index >= &self.center {
            (index - &self.center).to_i64().unwrap_or(i64::MAX)
        } else {
            -((&self.center - index).to_i64().unwrap_or(i64::MAX))
        };
        if !(-3..=4).contains(&offset) {
            return Err("EDS block index leaves the certified eight-term window".into());
        }
        let _ = ring;
        Ok(self.terms[(offset + 3) as usize].clone())
    }

    fn get_relative(
        &self,
        ring: &Ring,
        index: &BigUint,
        offset: i64,
        work: &mut Work,
    ) -> Result<BigUint, String> {
        if offset >= 0 {
            return self.get(ring, &(index + BigUint::from(offset as u64)));
        }
        let magnitude = BigUint::from((-offset) as u64);
        if index >= &magnitude {
            self.get(ring, &(index - &magnitude))
        } else {
            let reflected = self.get(ring, &(&magnitude - index))?;
            Ok(ring.sub(&ring.zero(), &reflected, work))
        }
    }
}

fn initial_block(
    ring: &Ring,
    point: &(BigUint, BigUint),
    work: &mut Work,
) -> Result<(EdsBlock, BigUint), String> {
    let seeds = eds_values(ring, point, 5, work)?;
    let negative_w2 = ring.sub(&ring.zero(), &seeds[2], work);
    let negative_w1 = ring.sub(&ring.zero(), &seeds[1], work);
    let w2_inverse = ring
        .inv(&seeds[2], work)
        .ok_or("EDS block W2 is not a unit")?;
    Ok((
        EdsBlock {
            center: ring.one(),
            terms: [
                negative_w2,
                negative_w1,
                seeds[0].clone(),
                seeds[1].clone(),
                seeds[2].clone(),
                seeds[3].clone(),
                seeds[4].clone(),
                seeds[5].clone(),
            ],
        },
        w2_inverse,
    ))
}

fn block_step(
    ring: &Ring,
    block: &EdsBlock,
    w2_inverse: &BigUint,
    add_one: bool,
    work: &mut Work,
) -> Result<EdsBlock, String> {
    let mut center = &block.center << 1usize;
    if add_one {
        center += 1u32;
    }
    let mut terms: [BigUint; 8] = std::array::from_fn(|_| ring.zero());
    for (slot, output) in terms.iter_mut().enumerate() {
        work.eds_recurrence_steps += 1;
        let offset = slot as i64 - 3;
        let (index, negate) = if offset >= 0 {
            (&center + BigUint::from(offset as u64), false)
        } else {
            let magnitude = BigUint::from((-offset) as u64);
            if magnitude > center {
                (&magnitude - &center, true)
            } else {
                (&center - magnitude, false)
            }
        };
        if index.is_zero() {
            *output = ring.zero();
            continue;
        }
        let value = if index.is_even() {
            let i = &index >> 1usize;
            let wi = block.get(ring, &i)?;
            let wip2 = block.get_relative(ring, &i, 2, work)?;
            let wim1 = block.get_relative(ring, &i, -1, work)?;
            let wim2 = block.get_relative(ring, &i, -2, work)?;
            let wip1 = block.get_relative(ring, &i, 1, work)?;
            let left = ring.mul(&wip2, &ring.mul(&wim1, &wim1, work), work);
            let right = ring.mul(&wim2, &ring.mul(&wip1, &wip1, work), work);
            let numerator = ring.mul(&wi, &ring.sub(&left, &right, work), work);
            ring.mul(&numerator, w2_inverse, work)
        } else {
            let i = (&index + 1u32) >> 1usize;
            let wip1 = block.get_relative(ring, &i, 1, work)?;
            let wim1 = block.get_relative(ring, &i, -1, work)?;
            let wim2 = block.get_relative(ring, &i, -2, work)?;
            let wi = block.get(ring, &i)?;
            let left = ring.mul(
                &wip1,
                &ring.mul(&wim1, &ring.mul(&wim1, &wim1, work), work),
                work,
            );
            let right = ring.mul(&wim2, &ring.mul(&wi, &ring.mul(&wi, &wi, work), work), work);
            ring.sub(&left, &right, work)
        };
        if negate {
            *output = ring.sub(&ring.zero(), &value, work);
        } else {
            *output = value;
        }
    }
    Ok(EdsBlock { center, terms })
}

fn eds_at(
    ring: &Ring,
    point: &(BigUint, BigUint),
    index: &BigUint,
    work: &mut Work,
) -> Result<(BigUint, u64), String> {
    if index.is_zero() {
        return Ok((ring.zero(), 0));
    }
    let (mut block, w2_inverse) = initial_block(ring, point, work)?;
    if index == &BigUint::one() {
        return Ok((ring.one(), 0));
    }
    let mut steps = 0u64;
    for bit in (0..index.bits() - 1).rev() {
        block = block_step(ring, &block, &w2_inverse, index.bit(bit), work)?;
        steps += 1;
    }
    Ok((block.terms[3].clone(), steps))
}

pub(super) fn periodic_phi(
    ring: &Ring,
    point: &(BigUint, BigUint),
    order: u64,
    unit_exponent: &BigUint,
    root_exponent: &BigUint,
    work: &mut Work,
) -> Result<(BigUint, u64), String> {
    let (numerator, steps1) = eds_at(ring, point, unit_exponent, work)?;
    let (denominator, steps2) = eds_at(ring, point, &(unit_exponent + order), work)?;
    let ratio = ring.mul(
        &numerator,
        &ring
            .inv(&denominator, work)
            .ok_or("periodic EDS denominator is not a unit")?,
        work,
    );
    Ok((ring.root_pow(&ratio, root_exponent, work), steps1 + steps2))
}

#[derive(Clone, Debug, Serialize)]
pub struct PeriodicTargetPrecision {
    pub precision: u32,
    pub phi_q: String,
    pub phi_q_minus_p: Option<String>,
    pub periodic_value: Option<String>,
    pub auditor_rho: Option<String>,
    pub predicted_value: Option<String>,
    pub identity_match: Option<bool>,
    pub miller_value: Option<String>,
    pub miller_normalization_match: Option<bool>,
}

#[derive(Clone, Debug, Serialize)]
pub struct PeriodicTargetRow {
    pub expected_scalar: u64,
    pub target: [u64; 2],
    pub values: Vec<PeriodicTargetPrecision>,
}

#[derive(Clone, Debug, Serialize)]
pub struct PeriodicPrecisionReport {
    pub precision: u32,
    pub unit_exponent: String,
    pub root_exponent: String,
    pub constant_c: String,
    pub drift_d: String,
    pub baseline_constant_c: String,
    pub baseline_drift_d: String,
    pub constant_match: bool,
    pub drift_match: bool,
    pub validated_rows: usize,
    pub identity_mismatches: Vec<u64>,
    pub miller_normalization_mismatches: Vec<u64>,
    pub coordinate_block_steps: u64,
    pub auditor_block_steps: u64,
    pub coordinate_work: Work,
    pub auditor_work: Work,
    pub baseline_miller_work: Work,
    pub stage_ratio_numerator: u64,
    pub stage_ratio_denominator: u64,
}

#[derive(Clone, Debug, Serialize)]
pub struct PeriodicEdsReport {
    pub schema: String,
    pub coordinate_input_only: bool,
    pub planted_scalar_excluded_from_periodic_input: bool,
    pub modulus: u64,
    pub subgroup_order: u64,
    pub targets_evaluated: usize,
    pub all_finite_identities_pass: bool,
    pub all_higher_precision_identities_pass: bool,
    pub higher_precision_reduction_pass: bool,
    pub all_miller_normalizations_match: bool,
    pub finite_stage_improvement: bool,
    pub replacement_claim: bool,
    pub cold_control_scalar: u64,
    pub cold_control_match: bool,
    pub cold_control_work: Work,
    pub ring_operations: u64,
    pub ring_operation_cap: u64,
    pub sub_rho_gate_pass: bool,
    pub decision: String,
    pub rows: Vec<PeriodicTargetRow>,
    pub precision_reports: Vec<PeriodicPrecisionReport>,
    pub scope: String,
}

fn lifted_point(
    baseline: &TorsionMillerReport,
    scalar: usize,
    precision_index: usize,
) -> Result<(BigUint, BigUint), String> {
    let source = &baseline.rows[scalar - 1].precision_rows[precision_index].lifted_point;
    Ok((
        BigUint::parse_bytes(source[0].as_bytes(), 10).ok_or("invalid lifted abscissa")?,
        BigUint::parse_bytes(source[1].as_bytes(), 10).ok_or("invalid lifted ordinate")?,
    ))
}

pub fn run_periodic_eds_gauge(config: &TorsionMillerConfig) -> Result<PeriodicEdsReport, String> {
    let baseline = run_torsion_miller_gauge(config)?;
    if !baseline.all_section_controls_pass || !baseline.higher_precision_reduction_pass {
        return Err("periodic EDS baseline section controls failed".into());
    }
    let r = config.subgroup_order;
    let mut rows: Vec<PeriodicTargetRow> = baseline
        .rows
        .iter()
        .map(|row| PeriodicTargetRow {
            expected_scalar: row.expected_scalar,
            target: row.target,
            values: Vec::new(),
        })
        .collect();
    let mut precision_reports = Vec::new();
    let mut periodic_sets: Vec<Vec<Option<BigUint>>> = Vec::new();
    let mut cold_control_work = Work::default();
    let mut cold_control_match = false;
    let mut total_ring_operations = 0u64;

    for (precision_index, &precision) in config.precisions.iter().enumerate() {
        let ring = Ring::new(config.modulus, config.a, config.b, precision);
        let unit_exponent = ring.p.pow(precision - 1) * (&ring.p - 1u32);
        let order_squared = BigUint::from(r) * BigUint::from(r);
        let mut coordinate_work = Work::default();
        coordinate_work.ring_inv += 1;
        let root_exponent = order_squared
            .modinv(&unit_exponent)
            .ok_or("periodic EDS root exponent is not invertible")?;
        let baseline_precision = &baseline.precision_reports[precision_index];
        let mut coordinate_block_steps = 0u64;
        let mut phi_values = vec![ring.zero()];
        for scalar in 1..r as usize {
            let point = lifted_point(&baseline, scalar, precision_index)?;
            let (phi, steps) = periodic_phi(
                &ring,
                &point,
                r,
                &unit_exponent,
                &root_exponent,
                &mut coordinate_work,
            )?;
            coordinate_block_steps += steps;
            phi_values.push(phi);
        }
        let constant = phi_values[1].clone();
        let constant_squared = ring.mul(&constant, &constant, &mut coordinate_work);
        let drift = ring
            .inv(&constant_squared, &mut coordinate_work)
            .ok_or("periodic EDS drift is not a unit")?;
        let mut drift_powers = vec![ring.one()];
        for scalar in 1..r as usize {
            let next = ring.mul(&drift_powers[scalar - 1], &drift, &mut coordinate_work);
            drift_powers.push(next);
        }
        let mut auditor_work = Work::default();
        let mut auditor_block_steps = 0u64;
        let generator = lifted_point(&baseline, 1, precision_index)?;
        let mut periodic_values = vec![None];
        let mut identity_mismatches = Vec::new();
        let mut miller_normalization_mismatches = Vec::new();
        for scalar in 1..r as usize {
            let miller_value = BigUint::parse_bytes(
                baseline.rows[scalar - 1].precision_rows[precision_index]
                    .primitive_value
                    .as_ref()
                    .unwrap()
                    .as_bytes(),
                10,
            )
            .unwrap();
            if scalar == 1 {
                periodic_values.push(None);
                rows[scalar - 1].values.push(PeriodicTargetPrecision {
                    precision,
                    phi_q: phi_values[scalar].to_str_radix(10),
                    phi_q_minus_p: None,
                    periodic_value: None,
                    auditor_rho: None,
                    predicted_value: None,
                    identity_match: None,
                    miller_value: Some(miller_value.to_str_radix(10)),
                    miller_normalization_match: None,
                });
                continue;
            }
            let periodic = ring.mul(
                &phi_values[scalar - 1],
                &ring.inv(&phi_values[scalar], &mut coordinate_work).unwrap(),
                &mut coordinate_work,
            );
            let (w_previous, steps1) = eds_at(
                &ring,
                &generator,
                &BigUint::from(scalar - 1),
                &mut auditor_work,
            )?;
            let (w_current, steps2) =
                eds_at(&ring, &generator, &BigUint::from(scalar), &mut auditor_work)?;
            auditor_block_steps += steps1 + steps2;
            let rho = ring.mul(
                &w_previous,
                &ring.inv(&w_current, &mut auditor_work).unwrap(),
                &mut auditor_work,
            );
            let predicted = ring.mul(
                &ring.mul(&constant, &rho, &mut auditor_work),
                &drift_powers[scalar],
                &mut auditor_work,
            );
            let identity_match = predicted == periodic;
            if !identity_match {
                identity_mismatches.push(scalar as u64);
            }
            let miller_match = periodic == miller_value;
            if !miller_match {
                miller_normalization_mismatches.push(scalar as u64);
            }
            rows[scalar - 1].values.push(PeriodicTargetPrecision {
                precision,
                phi_q: phi_values[scalar].to_str_radix(10),
                phi_q_minus_p: Some(phi_values[scalar - 1].to_str_radix(10)),
                periodic_value: Some(periodic.to_str_radix(10)),
                auditor_rho: Some(rho.to_str_radix(10)),
                predicted_value: Some(predicted.to_str_radix(10)),
                identity_match: Some(identity_match),
                miller_value: Some(miller_value.to_str_radix(10)),
                miller_normalization_match: Some(miller_match),
            });
            periodic_values.push(Some(periodic));
        }
        if precision_index == 0 {
            cold_control_work.ring_inv += 1;
            let scalar = config.formal_control_scalar as usize;
            let generator = lifted_point(&baseline, 1, precision_index)?;
            let q = lifted_point(&baseline, scalar, precision_index)?;
            let previous = lifted_point(&baseline, scalar - 1, precision_index)?;
            let (_phi_p, _) = periodic_phi(
                &ring,
                &generator,
                r,
                &unit_exponent,
                &root_exponent,
                &mut cold_control_work,
            )?;
            let (phi_q, _) = periodic_phi(
                &ring,
                &q,
                r,
                &unit_exponent,
                &root_exponent,
                &mut cold_control_work,
            )?;
            let (phi_previous, _) = periodic_phi(
                &ring,
                &previous,
                r,
                &unit_exponent,
                &root_exponent,
                &mut cold_control_work,
            )?;
            let phi_q_inverse = ring.inv(&phi_q, &mut cold_control_work).unwrap();
            let cold = ring.mul(&phi_previous, &phi_q_inverse, &mut cold_control_work);
            cold_control_match = Some(&cold) == periodic_values[scalar].as_ref();
        }
        total_ring_operations += coordinate_work.ring_operations()
            + auditor_work.ring_operations()
            + if precision_index == 0 {
                cold_control_work.ring_operations()
            } else {
                0
            };
        let baseline_miller_work = baseline_precision.work.miller;
        precision_reports.push(PeriodicPrecisionReport {
            precision,
            unit_exponent: unit_exponent.to_str_radix(10),
            root_exponent: root_exponent.to_str_radix(10),
            constant_c: constant.to_str_radix(10),
            drift_d: drift.to_str_radix(10),
            baseline_constant_c: baseline_precision.k2.constant_c.clone(),
            baseline_drift_d: baseline_precision.k2.drift_d.clone(),
            constant_match: constant.to_str_radix(10) == baseline_precision.k2.constant_c,
            drift_match: drift.to_str_radix(10) == baseline_precision.k2.drift_d,
            validated_rows: r as usize - 2,
            identity_mismatches,
            miller_normalization_mismatches,
            coordinate_block_steps,
            auditor_block_steps,
            coordinate_work,
            auditor_work,
            baseline_miller_work,
            stage_ratio_numerator: baseline_miller_work.ring_operations(),
            stage_ratio_denominator: coordinate_work.ring_operations(),
        });
        periodic_sets.push(periodic_values);
    }
    let all_finite_identities_pass = precision_reports[0].identity_mismatches.is_empty();
    let all_higher_precision_identities_pass = precision_reports[1..]
        .iter()
        .all(|report| report.identity_mismatches.is_empty());
    let higher_precision_reduction_pass = (1..r as usize).all(|scalar| {
        let Some(first) = &periodic_sets[0][scalar] else {
            return scalar == 1;
        };
        periodic_sets[1..].iter().all(|values| {
            values[scalar]
                .as_ref()
                .is_some_and(|value| value % &ring_p(config) == *first)
        })
    });
    let all_miller_normalizations_match = precision_reports
        .iter()
        .all(|report| report.miller_normalization_mismatches.is_empty());
    let finite_stage_improvement = all_finite_identities_pass
        && precision_reports[0]
            .miller_normalization_mismatches
            .is_empty()
        && precision_reports[0].stage_ratio_denominator
            < precision_reports[0].stage_ratio_numerator;
    let decision = if !all_finite_identities_pass || !cold_control_match {
        "implementation-unresolved"
    } else if !all_higher_precision_identities_pass || !higher_precision_reduction_pass {
        "higher-precision-refuted"
    } else {
        "finite-and-higher-precision-pass"
    };
    if total_ring_operations > config.max_ring_operations {
        return Err(format!(
            "periodic EDS ring-operation cap exceeded: {total_ring_operations} > {}",
            config.max_ring_operations
        ));
    }
    Ok(PeriodicEdsReport {
        schema: "prime-periodic-eds-gauge/v1".into(),
        coordinate_input_only: true,
        planted_scalar_excluded_from_periodic_input: true,
        modulus: config.modulus,
        subgroup_order: r,
        targets_evaluated: rows.len(),
        all_finite_identities_pass,
        all_higher_precision_identities_pass,
        higher_precision_reduction_pass,
        all_miller_normalizations_match,
        finite_stage_improvement,
        replacement_claim: finite_stage_improvement,
        cold_control_scalar: config.formal_control_scalar,
        cold_control_match,
        cold_control_work,
        ring_operations: total_ring_operations,
        ring_operation_cap: config.max_ring_operations,
        sub_rho_gate_pass: false,
        decision: decision.into(),
        rows,
        precision_reports,
        scope: "logarithmic-index periodic EDS instrument; known-index identities and stage-cost changes do not solve EDS Association or establish sub-rho ECDLP".into(),
    })
}

fn ring_p(config: &TorsionMillerConfig) -> BigUint {
    BigUint::from(config.modulus)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn config() -> TorsionMillerConfig {
        TorsionMillerConfig {
            modulus: 7,
            curve_order: 13,
            a: 0,
            b: 3,
            generator: [1, 2],
            subgroup_order: 13,
            precisions: [1, 4],
            identity_fit_scalars: [2, 3],
            formal_control_scalar: 5,
            max_ring_operations: 20_000_000,
        }
    }

    #[test]
    fn logarithmic_block_matches_linear_recurrence() {
        let cfg = config();
        let ring = Ring::new(cfg.modulus, cfg.a, cfg.b, 1);
        let point = (BigUint::from(1u32), BigUint::from(2u32));
        let mut work = Work::default();
        let linear = eds_values(&ring, &point, 2 * cfg.subgroup_order + 8, &mut work).unwrap();
        for (index, expected) in linear.iter().enumerate() {
            let (actual, _) = eds_at(&ring, &point, &BigUint::from(index), &mut work).unwrap();
            assert_eq!(&actual, expected, "index {index}");
        }
        for index in [cfg.modulus - 1, cfg.modulus - 1 + cfg.subgroup_order] {
            let (fast, _) = eds_at(&ring, &point, &BigUint::from(index), &mut work).unwrap();
            let linear = eds_values(&ring, &point, index + 1, &mut work).unwrap();
            assert_eq!(fast, linear[index as usize]);
        }
    }

    #[test]
    fn development_periodic_identity_and_replay() {
        let report = run_periodic_eds_gauge(&config()).unwrap();
        assert!(report.all_finite_identities_pass, "{report:?}");
        assert!(report.cold_control_match);
        assert_eq!(report.targets_evaluated, 12);
        let replay = run_periodic_eds_gauge(&config()).unwrap();
        assert_eq!(
            serde_json::to_vec(&report).unwrap(),
            serde_json::to_vec(&replay).unwrap()
        );
    }
}
