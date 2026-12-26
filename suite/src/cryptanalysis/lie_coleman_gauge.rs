//! Composite formal-Lie/Coleman elliptic-net gauge diagnostic.

use crate::cryptanalysis::canonical_lift::{ZpCurve, ZpInt};
use crate::cryptanalysis::coleman_integration::formal_group_scalar_mul;
use crate::cryptanalysis::coleman_integration::{
    iterated_coleman_integral, omega_holomorphic_series, PSeries,
};
use crate::cryptanalysis::nonanom_formal_log::{
    formal_z_projective, proj_hensel_lift, proj_scalar_mul, ZpProjPoint,
};
use num_bigint::{BigInt, BigUint};
use num_integer::Integer;
use num_traits::ToPrimitive;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Deserialize)]
pub struct LieColemanConfig {
    pub modulus: u64,
    pub a: u64,
    pub b: u64,
    pub generator: [u64; 2],
    pub subgroup_order: u64,
    pub precision: u32,
    pub series_terms: usize,
    pub formal_control_scalar: u64,
}

#[derive(Clone, Debug, Serialize)]
pub struct LieColemanRow {
    pub expected_scalar: u64,
    pub target: [u64; 2],
    pub generator_z_valuation: Option<u32>,
    pub target_z_valuation: Option<u32>,
    pub linear_candidate: Option<u64>,
    pub linear_verified: bool,
    pub quadratic_candidates: Vec<u64>,
    pub quadratic_verified_candidates: Vec<u64>,
    pub gauge_wrong_fits: usize,
    pub gauge_failures: Vec<u64>,
    pub error: Option<String>,
}

#[derive(Clone, Debug, Serialize)]
pub struct LieColemanReport {
    pub schema: String,
    pub coordinate_input_only: bool,
    pub planted_scalar_excluded_from_ratio_input: bool,
    pub modulus: u64,
    pub subgroup_order: u64,
    pub precision: u32,
    pub series_terms: usize,
    pub formal_control_scalar: u64,
    pub formal_linear_control_value: Option<u64>,
    pub formal_quadratic_control_value: Option<u64>,
    pub all_formal_controls_pass: bool,
    pub targets_evaluated: usize,
    pub error_calls: usize,
    pub linear_verified: usize,
    pub nontrivial_linear_verified: usize,
    pub quadratic_verified: usize,
    pub nontrivial_quadratic_verified: usize,
    pub gauge_rows_complete: usize,
    pub gauge_wrong_fits_total: usize,
    pub gauge_expected_wrong_total: usize,
    pub all_gauge_checks_pass: bool,
    pub rows: Vec<LieColemanRow>,
    pub scope: String,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum FpPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy)]
struct FpCurve {
    p: u64,
    a: u64,
    b: u64,
}

impl FpCurve {
    fn on_curve(&self, point: FpPoint) -> bool {
        match point {
            FpPoint::Infinity => true,
            FpPoint::Affine(x, y) => {
                (y as u128 * y as u128 % self.p as u128)
                    == ((x as u128 * x as u128 % self.p as u128 * x as u128
                        + self.a as u128 * x as u128
                        + self.b as u128)
                        % self.p as u128)
            }
        }
    }

    fn add(&self, left: FpPoint, right: FpPoint) -> Result<FpPoint, String> {
        match (left, right) {
            (FpPoint::Infinity, point) | (point, FpPoint::Infinity) => Ok(point),
            (FpPoint::Affine(x1, y1), FpPoint::Affine(x2, y2)) => {
                if x1 == x2 && (y1 + y2) % self.p == 0 {
                    return Ok(FpPoint::Infinity);
                }
                let slope = if x1 == x2 && y1 == y2 {
                    if y1 == 0 {
                        return Ok(FpPoint::Infinity);
                    }
                    let numerator =
                        (3 * (x1 as u128 * x1 as u128) + self.a as u128) % self.p as u128;
                    let denominator = mod_inv(2 * y1 % self.p, self.p)?;
                    (numerator * denominator as u128 % self.p as u128) as u64
                } else {
                    let numerator = (y2 + self.p - y1) % self.p;
                    let denominator = mod_inv((x2 + self.p - x1) % self.p, self.p)?;
                    (numerator as u128 * denominator as u128 % self.p as u128) as u64
                };
                let x3 =
                    ((slope as u128 * slope as u128 + 2 * self.p as u128 - x1 as u128 - x2 as u128)
                        % self.p as u128) as u64;
                let y3 = ((slope as u128 * ((x1 + self.p - x3) % self.p) as u128 + self.p as u128
                    - y1 as u128)
                    % self.p as u128) as u64;
                Ok(FpPoint::Affine(x3, y3))
            }
        }
    }

    fn mul(&self, mut point: FpPoint, mut scalar: u64) -> Result<FpPoint, String> {
        let mut out = FpPoint::Infinity;
        while scalar != 0 {
            if scalar & 1 == 1 {
                out = self.add(out, point)?;
            }
            scalar >>= 1;
            if scalar != 0 {
                point = self.add(point, point)?;
            }
        }
        Ok(out)
    }
}

fn mod_pow(mut a: u64, mut exponent: u64, p: u64) -> u64 {
    let mut out = 1u64;
    while exponent != 0 {
        if exponent & 1 == 1 {
            out = (out as u128 * a as u128 % p as u128) as u64;
        }
        a = (a as u128 * a as u128 % p as u128) as u64;
        exponent >>= 1;
    }
    out
}

fn mod_inv(a: u64, p: u64) -> Result<u64, String> {
    if a.is_multiple_of(p) {
        return Err("zero finite-field denominator".into());
    }
    Ok(mod_pow(a, p - 2, p))
}

fn ratio_mod_p(num: &ZpInt, denominator: &ZpInt, p: &BigInt) -> Option<u64> {
    let numerator_valuation = num.valuation();
    let denominator_valuation = denominator.valuation();
    if denominator_valuation > numerator_valuation {
        return None;
    }
    let scale = p.pow(denominator_valuation);
    let p_u64 = p.to_u64()?;
    let numerator = (&num.value / &scale).mod_floor(p).to_u64()?;
    let denominator = (&denominator.value / &scale).mod_floor(p).to_u64()?;
    let inverse = mod_inv(denominator, p_u64).ok()?;
    Some((numerator as u128 * inverse as u128 % p_u64 as u128) as u64)
}

struct FormalData {
    z: ZpInt,
    z_valuation: u32,
    log: ZpInt,
    iterated: ZpInt,
}

fn formal_data_from_z(omega: &PSeries, z: &ZpInt) -> Result<FormalData, String> {
    let log = omega
        .integrate()
        .ok_or("formal logarithm integration failed")?
        .evaluate(z);
    let iterated =
        iterated_coleman_integral(omega, omega, z).ok_or("iterated Coleman integration failed")?;
    Ok(FormalData {
        z: z.clone(),
        z_valuation: z.valuation(),
        log,
        iterated,
    })
}

fn formal_data(omega: &PSeries, point: &ZpProjPoint) -> Result<FormalData, String> {
    if !point.reduces_to_identity() {
        return Err("saturated point is not in the formal group".into());
    }
    let z = formal_z_projective(point).ok_or("formal z extraction failed")?;
    formal_data_from_z(omega, &z)
}

fn lifted_formal_data(
    curve: &ZpCurve,
    omega: &PSeries,
    point: FpPoint,
    order: u64,
) -> Result<FormalData, String> {
    let FpPoint::Affine(x, y) = point else {
        return Err("cannot lift the identity as an affine target".into());
    };
    let lifted =
        proj_hensel_lift(curve, &BigInt::from(x), &BigInt::from(y)).ok_or("Hensel lift failed")?;
    let saturated = proj_scalar_mul(curve, &lifted, &BigUint::from(order));
    formal_data(omega, &saturated)
}

fn error_row(expected_scalar: u64, target: [u64; 2], error: String) -> LieColemanRow {
    LieColemanRow {
        expected_scalar,
        target,
        generator_z_valuation: None,
        target_z_valuation: None,
        linear_candidate: None,
        linear_verified: false,
        quadratic_candidates: Vec::new(),
        quadratic_verified_candidates: Vec::new(),
        gauge_wrong_fits: 0,
        gauge_failures: Vec::new(),
        error: Some(error),
    }
}

pub fn run_lie_coleman_gauge(config: &LieColemanConfig) -> Result<LieColemanReport, String> {
    if config.modulus < 5
        || config.subgroup_order < 5
        || config.precision < 4
        || config.series_terms == 0
        || config.formal_control_scalar == 0
        || config.formal_control_scalar >= config.subgroup_order
    {
        return Err("invalid Lie/Coleman control parameters".into());
    }
    let finite = FpCurve {
        p: config.modulus,
        a: config.a,
        b: config.b,
    };
    let generator = FpPoint::Affine(config.generator[0], config.generator[1]);
    if !finite.on_curve(generator) {
        return Err("generator is not on the public curve".into());
    }
    if finite.mul(generator, config.subgroup_order)? != FpPoint::Infinity {
        return Err("generator does not have the declared subgroup order".into());
    }
    let p = BigInt::from(config.modulus);
    let curve = ZpCurve::new(
        BigInt::from(config.a),
        BigInt::from(config.b),
        &p,
        config.precision,
    );
    let omega = omega_holomorphic_series(&curve, config.series_terms);
    let generator_lift = proj_hensel_lift(
        &curve,
        &BigInt::from(config.generator[0]),
        &BigInt::from(config.generator[1]),
    )
    .ok_or("generator Hensel lift failed")?;
    let saturated_generator = proj_scalar_mul(
        &curve,
        &generator_lift,
        &BigUint::from(config.subgroup_order),
    );
    let generator_data = formal_data(&omega, &saturated_generator)?;
    let order_zp = ZpInt::new(BigInt::from(config.subgroup_order), &p, config.precision);
    let order_inverse = order_zp
        .inverse()
        .ok_or("formal gauge control requires a non-anomalous subgroup order")?;

    let control_z = formal_group_scalar_mul(
        &curve.a,
        &curve.b,
        &generator_data.z,
        config.formal_control_scalar,
    );
    let control_data = formal_data_from_z(&omega, &control_z)?;
    let formal_linear_control_value = ratio_mod_p(&control_data.log, &generator_data.log, &p);
    let formal_quadratic_control_value =
        ratio_mod_p(&control_data.iterated, &generator_data.iterated, &p);
    let all_formal_controls_pass = formal_linear_control_value
        == Some(config.formal_control_scalar % config.modulus)
        && formal_quadratic_control_value
            == Some(config.formal_control_scalar.pow(2) % config.modulus);

    let mut rows = Vec::with_capacity(config.subgroup_order as usize - 1);
    for expected_scalar in 1..config.subgroup_order {
        let target_point = finite.mul(generator, expected_scalar)?;
        let FpPoint::Affine(tx, ty) = target_point else {
            return Err("target generation reached the identity early".into());
        };
        let target = [tx, ty];
        let outcome = (|| {
            let target_data =
                lifted_formal_data(&curve, &omega, target_point, config.subgroup_order)?;
            let linear_candidate = ratio_mod_p(&target_data.log, &generator_data.log, &p);
            let linear_verified = linear_candidate
                .map(|candidate| finite.mul(generator, candidate) == Ok(target_point))
                .unwrap_or(false);
            let quadratic_ratio = ratio_mod_p(&target_data.iterated, &generator_data.iterated, &p);
            let quadratic_candidates = quadratic_ratio
                .map(|ratio| {
                    (0..config.modulus)
                        .filter(|candidate| {
                            (*candidate as u128 * *candidate as u128 % config.modulus as u128)
                                as u64
                                == ratio
                        })
                        .collect::<Vec<_>>()
                })
                .unwrap_or_default();
            let quadratic_verified_candidates = quadratic_candidates
                .iter()
                .copied()
                .filter(|candidate| finite.mul(generator, *candidate) == Ok(target_point))
                .collect::<Vec<_>>();
            let mut gauge_wrong_fits = 0usize;
            let mut gauge_failures = Vec::new();
            for candidate in 1..config.subgroup_order {
                let candidate_zp = ZpInt::new(BigInt::from(candidate), &p, config.precision);
                let correction = target_data
                    .log
                    .sub(&candidate_zp.mul(&generator_data.log))
                    .mul(&order_inverse);
                let reconstructed = candidate_zp
                    .mul(&generator_data.log)
                    .add(&order_zp.mul(&correction));
                if reconstructed == target_data.log {
                    if candidate != expected_scalar {
                        gauge_wrong_fits += 1;
                    }
                } else {
                    gauge_failures.push(candidate);
                }
            }
            Ok(LieColemanRow {
                expected_scalar,
                target,
                generator_z_valuation: Some(generator_data.z_valuation),
                target_z_valuation: Some(target_data.z_valuation),
                linear_candidate,
                linear_verified,
                quadratic_candidates,
                quadratic_verified_candidates,
                gauge_wrong_fits,
                gauge_failures,
                error: None,
            })
        })();
        rows.push(
            outcome.unwrap_or_else(|error: String| error_row(expected_scalar, target, error)),
        );
    }
    let error_calls = rows.iter().filter(|row| row.error.is_some()).count();
    let linear_verified = rows.iter().filter(|row| row.linear_verified).count();
    let nontrivial_linear_verified = rows
        .iter()
        .filter(|row| row.expected_scalar != 1 && row.linear_verified)
        .count();
    let quadratic_verified = rows
        .iter()
        .filter(|row| !row.quadratic_verified_candidates.is_empty())
        .count();
    let nontrivial_quadratic_verified = rows
        .iter()
        .filter(|row| row.expected_scalar != 1 && !row.quadratic_verified_candidates.is_empty())
        .count();
    let gauge_rows_complete = rows
        .iter()
        .filter(|row| {
            row.error.is_none()
                && row.gauge_failures.is_empty()
                && row.gauge_wrong_fits == config.subgroup_order as usize - 2
        })
        .count();
    let gauge_wrong_fits_total = rows.iter().map(|row| row.gauge_wrong_fits).sum();
    let gauge_expected_wrong_total = rows.len() * (config.subgroup_order as usize - 2);
    let all_gauge_checks_pass =
        gauge_rows_complete == rows.len() && gauge_wrong_fits_total == gauge_expected_wrong_total;
    Ok(LieColemanReport {
        schema: "prime-lie-coleman-gauge/v1".into(),
        coordinate_input_only: true,
        planted_scalar_excluded_from_ratio_input: true,
        modulus: config.modulus,
        subgroup_order: config.subgroup_order,
        precision: config.precision,
        series_terms: config.series_terms,
        formal_control_scalar: config.formal_control_scalar,
        formal_linear_control_value,
        formal_quadratic_control_value,
        all_formal_controls_pass,
        targets_evaluated: rows.len(),
        error_calls,
        linear_verified,
        nontrivial_linear_verified,
        quadratic_verified,
        nontrivial_quadratic_verified,
        gauge_rows_complete,
        gauge_wrong_fits_total,
        gauge_expected_wrong_total,
        all_gauge_checks_pass,
        rows,
        scope: "bounded local Lie/Coleman identifiability diagnostic; isolated replay hits and free-gauge fits are not sub-rho evidence".into(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn config() -> LieColemanConfig {
        LieColemanConfig {
            modulus: 7,
            a: 0,
            b: 3,
            generator: [1, 2],
            subgroup_order: 13,
            precision: 6,
            series_terms: 1,
            formal_control_scalar: 5,
        }
    }

    #[test]
    fn development_panel_has_formal_controls_and_complete_gauge() {
        let report = run_lie_coleman_gauge(&config()).unwrap();
        assert_eq!(report.targets_evaluated, 12);
        assert!(report.all_formal_controls_pass, "{report:?}");
        assert!(report.all_gauge_checks_pass, "{report:?}");
        assert_eq!(report.error_calls, 0);
        assert_eq!(report.gauge_wrong_fits_total, 12 * 11);
        let replay = run_lie_coleman_gauge(&config()).unwrap();
        assert_eq!(
            serde_json::to_vec(&report).unwrap(),
            serde_json::to_vec(&replay).unwrap()
        );
    }
}
