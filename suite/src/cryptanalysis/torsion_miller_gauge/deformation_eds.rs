//! Quadratic diagonal relations for EDS ratios and their deformation derivatives.

use super::periodic_eds::periodic_phi;
use super::{count_points, eds_values, torsion_section, Ring, Work};
use crate::cryptanalysis::weak_curves::arith::{is_probable_prime, AffinePoint, Ec};
use num_bigint::BigUint;
use num_traits::{ToPrimitive, Zero};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Deserialize)]
pub struct DeformationEdsConfig {
    pub modulus: u64,
    pub curve_order: u64,
    pub a: u64,
    pub b: u64,
    pub generator: [u64; 2],
    pub subgroup_order: u64,
    pub deformation_lambdas: [u64; 3],
    pub degree: u8,
    pub control_seed: u64,
    pub max_ring_operations: u64,
}

#[derive(Clone, Debug, Serialize)]
pub struct DeformationTargetRow {
    pub expected_scalar: u64,
    pub target: [u64; 2],
    pub public_features: [u64; 4],
    pub rho: u64,
    pub deformation_delta: u64,
    pub deformation_residual_1: u64,
    pub deformation_residual_2: u64,
    pub random_control: u64,
    pub planted_control: u64,
}

#[derive(Clone, Debug, Serialize)]
pub struct PolynomialCertificate {
    pub coefficients: Vec<u64>,
    pub target_active: bool,
    pub replay_pass: bool,
}

#[derive(Clone, Debug, Serialize)]
pub struct RelationRankReport {
    pub arm: String,
    pub rows: usize,
    pub public_columns: usize,
    pub target_columns: usize,
    pub public_rank: usize,
    pub full_rank: usize,
    pub target_relation_count: usize,
    pub certificates: Vec<PolynomialCertificate>,
}

#[derive(Clone, Debug, Serialize)]
pub struct DeformationEdsReport {
    pub schema: String,
    pub coordinate_input_only: bool,
    pub planted_scalar_excluded_from_feature_input: bool,
    pub modulus: u64,
    pub subgroup_order: u64,
    pub degree: u8,
    pub screen_admitted: bool,
    pub targets_evaluated: usize,
    pub deformation_identity_pass: bool,
    pub planted_control_pass: bool,
    pub random_control_pass: bool,
    pub all_controls_pass: bool,
    pub rho_relation_count: Option<usize>,
    pub derivative_relation_count: Option<usize>,
    pub decision: String,
    pub ring_operations: u64,
    pub rank_operations: u64,
    pub feature_operations: u64,
    pub operation_cap: u64,
    pub sub_rho_gate_pass: bool,
    pub rows: Vec<DeformationTargetRow>,
    pub rank_reports: Vec<RelationRankReport>,
    pub work: Work,
    pub scope: String,
}

#[derive(Clone, Debug)]
struct RankedMatrix {
    rank: usize,
    pivots: Vec<usize>,
    rref: Vec<Vec<u64>>,
}

fn add(a: u64, b: u64, p: u64, operations: &mut u64) -> u64 {
    *operations += 1;
    ((a as u128 + b as u128) % p as u128) as u64
}

fn sub(a: u64, b: u64, p: u64, operations: &mut u64) -> u64 {
    *operations += 1;
    (a % p + p - b % p) % p
}

fn mul(a: u64, b: u64, p: u64, operations: &mut u64) -> u64 {
    *operations += 1;
    (a as u128 * b as u128 % p as u128) as u64
}

fn inv(a: u64, p: u64, operations: &mut u64) -> Option<u64> {
    *operations += 1;
    if a == 0 {
        return None;
    }
    let mut base = a as u128;
    let mut exponent = p - 2;
    let mut out = 1u128;
    while exponent != 0 {
        if exponent & 1 == 1 {
            out = out * base % p as u128;
        }
        base = base * base % p as u128;
        exponent >>= 1;
    }
    Some(out as u64)
}

fn rank_matrix(mut matrix: Vec<Vec<u64>>, p: u64, operations: &mut u64) -> RankedMatrix {
    if matrix.is_empty() {
        return RankedMatrix {
            rank: 0,
            pivots: Vec::new(),
            rref: matrix,
        };
    }
    let rows = matrix.len();
    let columns = matrix[0].len();
    let mut pivots = Vec::new();
    let mut pivot_row = 0usize;
    for column in 0..columns {
        let Some(found) = (pivot_row..rows).find(|&row| matrix[row][column] != 0) else {
            continue;
        };
        matrix.swap(pivot_row, found);
        let inverse = inv(matrix[pivot_row][column], p, operations).unwrap();
        for j in column..columns {
            matrix[pivot_row][j] = mul(matrix[pivot_row][j], inverse, p, operations);
        }
        for row in 0..rows {
            if row == pivot_row || matrix[row][column] == 0 {
                continue;
            }
            let factor = matrix[row][column];
            for j in column..columns {
                let product = mul(factor, matrix[pivot_row][j], p, operations);
                matrix[row][j] = sub(matrix[row][j], product, p, operations);
            }
        }
        pivots.push(column);
        pivot_row += 1;
        if pivot_row == rows {
            break;
        }
    }
    RankedMatrix {
        rank: pivots.len(),
        pivots,
        rref: matrix,
    }
}

fn public_exponents() -> Vec<[u8; 4]> {
    let mut out = Vec::new();
    for degree in 0..=2 {
        for i in 0..=degree {
            for j in 0..=degree - i {
                for k in 0..=degree - i - j {
                    let l = degree - i - j - k;
                    out.push([i as u8, j as u8, k as u8, l as u8]);
                }
            }
        }
    }
    out
}

fn evaluate_public(
    exponents: &[[u8; 4]],
    features: &[u64; 4],
    p: u64,
    operations: &mut u64,
) -> Vec<u64> {
    exponents
        .iter()
        .map(|exponent| {
            let mut value = 1u64;
            for (coordinate, &power) in features.iter().zip(exponent) {
                for _ in 0..power {
                    value = mul(value, *coordinate, p, operations);
                }
            }
            value
        })
        .collect()
}

fn full_rows(
    features: &[[u64; 4]],
    targets: &[u64],
    exponents: &[[u8; 4]],
    p: u64,
    operations: &mut u64,
) -> (Vec<Vec<u64>>, Vec<Vec<u64>>) {
    let mut public = Vec::with_capacity(features.len());
    let mut full = Vec::with_capacity(features.len());
    for (feature, &target) in features.iter().zip(targets) {
        let public_row = evaluate_public(exponents, feature, p, operations);
        let mut full_row = public_row.clone();
        full_row.push(target);
        for coordinate in feature {
            full_row.push(mul(target, *coordinate, p, operations));
        }
        full_row.push(mul(target, target, p, operations));
        public.push(public_row);
        full.push(full_row);
    }
    (public, full)
}

fn certificates(
    ranked: &RankedMatrix,
    rows: &[Vec<u64>],
    public_columns: usize,
    p: u64,
    operations: &mut u64,
) -> Vec<PolynomialCertificate> {
    let columns = public_columns + 6;
    let mut free = Vec::new();
    for column in 0..columns {
        if !ranked.pivots.contains(&column) {
            free.push(column);
        }
    }
    let mut out = Vec::new();
    for free_column in free {
        let mut coefficients = vec![0u64; columns];
        coefficients[free_column] = 1;
        for (row, &pivot) in ranked.pivots.iter().enumerate() {
            coefficients[pivot] = sub(0, ranked.rref[row][free_column], p, operations);
        }
        let target_active = coefficients[public_columns..]
            .iter()
            .any(|&value| value != 0);
        if !target_active {
            continue;
        }
        let replay_pass = rows.iter().all(|row| {
            let mut value = 0u64;
            for (&coefficient, &entry) in coefficients.iter().zip(row) {
                let product = mul(coefficient, entry, p, operations);
                value = add(value, product, p, operations);
            }
            value == 0
        });
        out.push(PolynomialCertificate {
            coefficients,
            target_active,
            replay_pass,
        });
    }
    out
}

fn relation_report(
    arm: &str,
    features: &[[u64; 4]],
    targets: &[u64],
    exponents: &[[u8; 4]],
    p: u64,
    operations: &mut u64,
) -> RelationRankReport {
    let (public, full) = full_rows(features, targets, exponents, p, operations);
    let public_ranked = rank_matrix(public, p, operations);
    let full_ranked = rank_matrix(full.clone(), p, operations);
    let target_columns = 6usize;
    let target_relation_count = target_columns - (full_ranked.rank - public_ranked.rank);
    RelationRankReport {
        arm: arm.into(),
        rows: features.len(),
        public_columns: exponents.len(),
        target_columns,
        public_rank: public_ranked.rank,
        full_rank: full_ranked.rank,
        target_relation_count,
        certificates: certificates(&full_ranked, &full, exponents.len(), p, operations),
    }
}

fn splitmix_finalizer(mut state: u64) -> u64 {
    state = (state ^ (state >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    state = (state ^ (state >> 27)).wrapping_mul(0x94D049BB133111EB);
    state ^ (state >> 31)
}

fn random_control(seed: u64, scalar: u64, p: u64) -> u64 {
    let state = seed.wrapping_add(0x9E3779B97F4A7C15u64.wrapping_mul(scalar + 1));
    1 + splitmix_finalizer(state) % (p - 1)
}

fn big_to_u64(value: &BigUint) -> u64 {
    value.to_u64().unwrap()
}

pub fn run_deformation_eds_gauge(
    config: &DeformationEdsConfig,
) -> Result<DeformationEdsReport, String> {
    let p_big = BigUint::from(config.modulus);
    let r_big = BigUint::from(config.subgroup_order);
    if config.modulus < 5
        || config.subgroup_order < 7
        || config.curve_order != config.subgroup_order
        || !is_probable_prime(&p_big)
        || !is_probable_prime(&r_big)
        || config.deformation_lambdas != [0, 1, 2]
        || config.degree != 2
    {
        return Err("invalid deformation EDS parameters".into());
    }
    if count_points(config.a, config.b, config.modulus) != config.curve_order {
        return Err("curve order fails exhaustive counting".into());
    }
    let ec = Ec::new(&p_big, &BigUint::from(config.a), &BigUint::from(config.b));
    let generator = AffinePoint::Affine(
        BigUint::from(config.generator[0]),
        BigUint::from(config.generator[1]),
    );
    if !ec.is_on_curve(&generator) || ec.mul(&generator, &r_big) != AffinePoint::Infinity {
        return Err("generator fails the subgroup certificate".into());
    }
    let mut points = vec![AffinePoint::Infinity];
    for scalar in 1..config.subgroup_order {
        points.push(ec.mul(&generator, &BigUint::from(scalar)));
    }
    let affine = |scalar: usize| -> Result<(u64, u64), String> {
        let AffinePoint::Affine(x, y) = &points[scalar] else {
            return Err("target generation reached identity early".into());
        };
        Ok((big_to_u64(x), big_to_u64(y)))
    };
    let mut work = Work::default();
    let base = Ring::new(config.modulus, config.a, config.b, 1);
    let unit_exponent = &base.p - 1u32;
    work.ring_inv += 1;
    let root_exponent = (BigUint::from(config.subgroup_order)
        * BigUint::from(config.subgroup_order))
    .modinv(&unit_exponent)
    .ok_or("periodic root exponent is not invertible")?;
    let mut phi_values = vec![BigUint::zero()];
    for scalar in 1..config.subgroup_order as usize {
        let (x, y) = affine(scalar)?;
        let (phi, _) = periodic_phi(
            &base,
            &(BigUint::from(x), BigUint::from(y)),
            config.subgroup_order,
            &unit_exponent,
            &root_exponent,
            &mut work,
        )?;
        phi_values.push(phi);
    }
    let base_point = (
        BigUint::from(config.generator[0]),
        BigUint::from(config.generator[1]),
    );
    let base_eds = eds_values(&base, &base_point, config.subgroup_order, &mut work)?;
    let modulus2 = base.p.pow(2);
    let mut lifted_rhos = Vec::new();
    for &lambda in &config.deformation_lambdas {
        let lifted_a = config.a + config.modulus * lambda;
        let ring = Ring::new(config.modulus, lifted_a, config.b, 2);
        let section = torsion_section(
            &ring,
            &base_point.0,
            &base_point.1,
            config.subgroup_order,
            &mut work,
        )?;
        let eds = eds_values(&ring, &section.affine, config.subgroup_order, &mut work)?;
        let mut rho = vec![BigUint::zero()];
        for scalar in 1..config.subgroup_order as usize {
            if scalar == 1 {
                rho.push(BigUint::zero());
            } else {
                let inverse = ring
                    .inv(&eds[scalar], &mut work)
                    .ok_or("EDS denominator is not a unit")?;
                rho.push(ring.mul(&eds[scalar - 1], &inverse, &mut work));
            }
        }
        lifted_rhos.push(rho);
    }

    let mut rows = Vec::new();
    let mut features = Vec::new();
    let mut rho_values = Vec::new();
    let mut delta_values = Vec::new();
    let mut random_values = Vec::new();
    let mut planted_values = Vec::new();
    let mut deformation_identity_pass = true;
    let mut arithmetic = 0u64;
    let mut feature_operations = 0u64;
    for scalar in 2..config.subgroup_order as usize {
        let (x, y) = affine(scalar)?;
        let s = big_to_u64(&phi_values[scalar]);
        let t = big_to_u64(&phi_values[scalar - 1]);
        let public = [x, y, s, t];
        let rho_inverse = inv(
            big_to_u64(&base_eds[scalar]),
            config.modulus,
            &mut feature_operations,
        )
        .ok_or("base EDS denominator is zero")?;
        let rho = mul(
            big_to_u64(&base_eds[scalar - 1]),
            rho_inverse,
            config.modulus,
            &mut feature_operations,
        );
        if big_to_u64(&(&lifted_rhos[0][scalar] % &base.p)) != rho {
            return Err("deformation zero does not reduce to the base EDS ratio".into());
        }
        let mut difference = |left: &BigUint, right: &BigUint| -> BigUint {
            feature_operations += 1;
            if left >= right {
                left - right
            } else {
                &modulus2 - (right - left)
            }
        };
        let residual1 = difference(&lifted_rhos[1][scalar], &lifted_rhos[0][scalar]);
        let residual2 = difference(&lifted_rhos[2][scalar], &lifted_rhos[0][scalar]);
        if !(&residual1 % &base.p).is_zero() || !(&residual2 % &base.p).is_zero() {
            return Err("deformation residual has a nonzero reduction".into());
        }
        feature_operations += 1;
        if residual2 != (BigUint::from(2u32) * &residual1) % &modulus2 {
            deformation_identity_pass = false;
        }
        let delta = big_to_u64(&((&residual1 / &base.p) % &base.p));
        let random = random_control(config.control_seed, scalar as u64, config.modulus);
        let mut planted = 1u64;
        for (coefficient, value) in [(2, x), (3, y), (4, s), (5, t)] {
            planted = add(
                planted,
                mul(coefficient, value, config.modulus, &mut feature_operations),
                config.modulus,
                &mut feature_operations,
            );
        }
        for (left, right) in [(x, x), (x, y), (s, t)] {
            planted = add(
                planted,
                mul(left, right, config.modulus, &mut feature_operations),
                config.modulus,
                &mut feature_operations,
            );
        }
        features.push(public);
        rho_values.push(rho);
        delta_values.push(delta);
        random_values.push(random);
        planted_values.push(planted);
        rows.push(DeformationTargetRow {
            expected_scalar: scalar as u64,
            target: [x, y],
            public_features: public,
            rho,
            deformation_delta: delta,
            deformation_residual_1: big_to_u64(&residual1),
            deformation_residual_2: big_to_u64(&residual2),
            random_control: random,
            planted_control: planted,
        });
    }
    let exponents = public_exponents();
    let screen_admitted = rows.len() >= exponents.len() + 6;
    let mut rank_reports = Vec::new();
    if screen_admitted {
        for (arm, targets) in [
            ("rho", &rho_values),
            ("derivative", &delta_values),
            ("random", &random_values),
            ("planted", &planted_values),
        ] {
            rank_reports.push(relation_report(
                arm,
                &features,
                targets,
                &exponents,
                config.modulus,
                &mut arithmetic,
            ));
        }
    }
    let rho_report = rank_reports.iter().find(|report| report.arm == "rho");
    let derivative_report = rank_reports
        .iter()
        .find(|report| report.arm == "derivative");
    let random_report = rank_reports.iter().find(|report| report.arm == "random");
    let planted_report = rank_reports.iter().find(|report| report.arm == "planted");
    let random_control_pass =
        screen_admitted && random_report.is_some_and(|report| report.target_relation_count == 0);
    let planted_control_pass = screen_admitted
        && planted_report.is_some_and(|report| {
            report.target_relation_count > 0
                && report
                    .certificates
                    .iter()
                    .any(|certificate| certificate.replay_pass)
        });
    let all_controls_pass = deformation_identity_pass
        && (!screen_admitted || (random_control_pass && planted_control_pass));
    let rho_relation_count = rho_report.map(|report| report.target_relation_count);
    let derivative_relation_count = derivative_report.map(|report| report.target_relation_count);
    let decision = if !all_controls_pass {
        "implementation-unresolved"
    } else if !screen_admitted {
        "development-arithmetic-only"
    } else if rho_relation_count.is_some_and(|count| count > 0)
        || derivative_relation_count.is_some_and(|count| count > 0)
    {
        "quadratic-relation-signal"
    } else {
        "bounded-quadratic-null"
    };
    let ring_operations = work.ring_operations();
    let total_operations = ring_operations + arithmetic + feature_operations;
    if total_operations > config.max_ring_operations {
        return Err("deformation EDS operation cap exceeded".into());
    }
    Ok(DeformationEdsReport {
        schema: "prime-deformation-eds-gauge/v1".into(),
        coordinate_input_only: true,
        planted_scalar_excluded_from_feature_input: true,
        modulus: config.modulus,
        subgroup_order: config.subgroup_order,
        degree: config.degree,
        screen_admitted,
        targets_evaluated: rows.len(),
        deformation_identity_pass,
        planted_control_pass,
        random_control_pass,
        all_controls_pass,
        rho_relation_count,
        derivative_relation_count,
        decision: decision.into(),
        ring_operations,
        rank_operations: arithmetic,
        feature_operations,
        operation_cap: config.max_ring_operations,
        sub_rho_gate_pass: false,
        rows,
        rank_reports,
        work,
        scope: "bounded quadratic diagonal/deformation EDS relation diagnostic; rank signals require explicit polynomial replay and a fresh coordinate-only cost protocol".into(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn config(p: u64) -> DeformationEdsConfig {
        if p == 7 {
            DeformationEdsConfig {
                modulus: 7,
                curve_order: 13,
                a: 0,
                b: 3,
                generator: [1, 2],
                subgroup_order: 13,
                deformation_lambdas: [0, 1, 2],
                degree: 2,
                control_seed: 66,
                max_ring_operations: 20_000_000,
            }
        } else {
            DeformationEdsConfig {
                modulus: 67,
                curve_order: 53,
                a: 3,
                b: 5,
                generator: [1, 3],
                subgroup_order: 53,
                deformation_lambdas: [0, 1, 2],
                degree: 2,
                control_seed: 66,
                max_ring_operations: 200_000_000,
            }
        }
    }

    #[test]
    fn quadratic_layout_and_development_deformations() {
        let exponents = public_exponents();
        assert_eq!(exponents.len(), 15);
        let report = run_deformation_eds_gauge(&config(7)).unwrap();
        assert_eq!(report.targets_evaluated, 11);
        assert!(!report.screen_admitted);
        assert!(report.deformation_identity_pass);
        assert!(report.all_controls_pass);
        assert_eq!(report.decision, "development-arithmetic-only");
    }

    #[test]
    fn frozen_size_planted_and_random_controls() {
        let report = run_deformation_eds_gauge(&config(67)).unwrap();
        assert!(report.screen_admitted);
        assert_eq!(report.targets_evaluated, 51);
        assert!(report.all_controls_pass, "{report:?}");
        assert!(report.random_control_pass);
        assert!(report.planted_control_pass);
        let replay = run_deformation_eds_gauge(&config(67)).unwrap();
        assert_eq!(
            serde_json::to_vec(&report).unwrap(),
            serde_json::to_vec(&replay).unwrap()
        );
    }
}
