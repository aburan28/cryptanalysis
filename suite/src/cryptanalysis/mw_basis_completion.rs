//! Target-dependent rational lifts with height-pairing relation proposals.
//!
//! Numerical heights are used only to propose Mordell--Weil basis completions.
//! Every relation is certified by exact rational arithmetic, and every auxiliary
//! reduction logarithm is determined by the modular relation system before a
//! target recovery is accepted.

use std::collections::HashSet;
use std::time::{Duration, Instant};

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive, Zero};
use serde::{Deserialize, Serialize};

use crate::cryptanalysis::factoring::arith::is_probable_prime;
use crate::cryptanalysis::xedni_lift::PlaneCubicPoint;
use crate::cryptanalysis::xedni_solver::find_relations_modular_kernel_lll_with_checkpoint;

#[derive(Clone, Debug, Deserialize)]
pub struct MwBasisConfig {
    pub modulus: String,
    pub a: String,
    pub b: String,
    pub generator: [String; 2],
    pub subgroup_order: String,
    pub target: [String; 2],
    pub max_x_numerator_abs: i64,
    pub max_x_denominator: i64,
    pub max_points: usize,
    pub height_duplications: u32,
    pub height_residual_tolerance: f64,
    pub height_rational_denominator_bound: i64,
    pub num_aux_primes: usize,
    pub max_coeff_abs: i64,
    pub max_exact_checks: usize,
}

#[derive(Clone, Debug, Default, Eq, PartialEq, Serialize)]
pub struct MwWork {
    pub setup_checks: u64,
    pub global_curve_checks: u64,
    pub coordinate_reductions: u64,
    pub rational_x_evaluations: u64,
    pub rational_square_tests: u64,
    pub global_group_ops: u64,
    pub height_duplications: u64,
    pub height_pairings: u64,
    pub height_basis_solves: u64,
    pub height_rational_reconstructions: u64,
    pub aux_curve_group_ops: u64,
    pub relation_lll_calls: u64,
    pub rational_cert_checks: u64,
    pub relation_classifications: u64,
    pub modular_rref_ops: u64,
    pub source_group_ops: u64,
    pub replay_group_ops: u64,
    pub total_charged_ops: u64,
}

impl MwWork {
    fn add(&mut self, other: &Self) {
        self.setup_checks += other.setup_checks;
        self.global_curve_checks += other.global_curve_checks;
        self.coordinate_reductions += other.coordinate_reductions;
        self.rational_x_evaluations += other.rational_x_evaluations;
        self.rational_square_tests += other.rational_square_tests;
        self.global_group_ops += other.global_group_ops;
        self.height_duplications += other.height_duplications;
        self.height_pairings += other.height_pairings;
        self.height_basis_solves += other.height_basis_solves;
        self.height_rational_reconstructions += other.height_rational_reconstructions;
        self.aux_curve_group_ops += other.aux_curve_group_ops;
        self.relation_lll_calls += other.relation_lll_calls;
        self.rational_cert_checks += other.rational_cert_checks;
        self.relation_classifications += other.relation_classifications;
        self.modular_rref_ops += other.modular_rref_ops;
        self.source_group_ops += other.source_group_ops;
        self.replay_group_ops += other.replay_group_ops;
    }

    fn charged_ops(&self) -> u64 {
        self.setup_checks
            + self.global_curve_checks
            + self.coordinate_reductions
            + self.rational_x_evaluations
            + self.rational_square_tests
            + self.global_group_ops
            + self.height_duplications
            + self.height_pairings
            + self.height_basis_solves
            + self.height_rational_reconstructions
            + self.aux_curve_group_ops
            + self.relation_lll_calls
            + self.rational_cert_checks
            + self.relation_classifications
            + self.modular_rref_ops
            + self.source_group_ops
            + self.replay_group_ops
    }

    fn finalize(&mut self) {
        self.total_charged_ops = self.charged_ops();
    }
}

#[derive(Clone, Debug)]
struct MwInvocation {
    started: Instant,
    completed_work: MwWork,
    max_operations: u64,
    max_elapsed: Duration,
}

impl MwInvocation {
    fn new(completed_work: MwWork) -> Self {
        Self {
            started: Instant::now(),
            completed_work,
            max_operations: 200_000_000,
            max_elapsed: Duration::from_secs(300),
        }
    }

    fn check(&self, work: &MwWork, extra_operations: u64) -> Result<(), String> {
        let operations = self.completed_work.charged_ops() + work.charged_ops() + extra_operations;
        if self.max_operations == 0
            || operations > self.max_operations
            || self.started.elapsed() >= self.max_elapsed
        {
            return Err(format!(
                "resource limit exceeded: operations={operations}, elapsed_ms={}",
                self.started.elapsed().as_millis()
            ));
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct MwRelation {
    pub source: String,
    pub coefficients: Vec<i64>,
    pub quotient_coefficients: Vec<String>,
    pub classification: String,
    pub residual: bool,
    pub target_coefficient: String,
    pub auxiliary_coefficients: Vec<i64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct MwHeightProposal {
    pub coefficients: Vec<i64>,
    pub residual: f64,
    pub exact: bool,
}

#[derive(Clone, Debug, Serialize)]
pub struct MwTargetReport {
    pub target: [String; 2],
    pub evaluator_scalar: Option<String>,
    pub scalar_agrees: Option<bool>,
    pub forced_classification: Option<String>,
    pub curve_a: String,
    pub curve_b: String,
    pub points: Vec<[String; 2]>,
    pub height_gram: Vec<Vec<f64>>,
    pub numerical_basis_indices: Vec<usize>,
    pub height_proposals: Vec<MwHeightProposal>,
    pub relations: Vec<MwRelation>,
    pub auxiliary_rank: Option<usize>,
    pub recovered_discrete_log: Option<String>,
    pub verified: bool,
    pub honest_positive: bool,
    pub error: Option<String>,
    pub resource_limit_exceeded: bool,
    pub complete: bool,
    pub work: MwWork,
}

impl MwTargetReport {
    fn forced(
        target: [String; 2],
        classification: &str,
        scalar: BigInt,
        order: &BigInt,
        curve_a: String,
        curve_b: String,
        mut work: MwWork,
    ) -> Self {
        work.finalize();
        Self {
            target,
            evaluator_scalar: None,
            scalar_agrees: None,
            forced_classification: Some(classification.to_string()),
            curve_a,
            curve_b,
            points: Vec::new(),
            height_gram: Vec::new(),
            numerical_basis_indices: Vec::new(),
            height_proposals: Vec::new(),
            relations: Vec::new(),
            auxiliary_rank: Some(1),
            recovered_discrete_log: Some(scalar.mod_floor(order).to_string()),
            verified: false,
            honest_positive: false,
            error: None,
            resource_limit_exceeded: false,
            complete: true,
            work,
        }
    }
}

#[derive(Clone, Debug, Serialize)]
pub struct MwBasisReport {
    pub schema: String,
    pub coordinate_input_only: bool,
    pub targets_evaluated: usize,
    pub forced_targets: usize,
    pub certified_residual_relations: usize,
    pub verified_recoveries: usize,
    pub honest_positive_targets: usize,
    pub errors: usize,
    #[serde(skip)]
    pub elapsed_milliseconds: u64,
    pub resource_limit_exceeded: bool,
    pub complete: bool,
    pub all_recoveries_replayed: bool,
    pub scope: String,
    pub targets: Vec<MwTargetReport>,
    pub work: MwWork,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum RationalPoint {
    Infinity,
    Affine(BigRational, BigRational),
}

impl RationalPoint {
    fn affine(x: BigRational, y: BigRational) -> Self {
        Self::Affine(x, y)
    }

    fn coordinates(&self) -> Option<(&BigRational, &BigRational)> {
        match self {
            Self::Infinity => None,
            Self::Affine(x, y) => Some((x, y)),
        }
    }

    fn serialize(&self) -> Result<[String; 2], String> {
        let (x, y) = self
            .coordinates()
            .ok_or("unexpected infinity in retained affine points")?;
        Ok([x.to_string(), y.to_string()])
    }
}

#[derive(Clone, Debug)]
struct RationalCurve {
    a: BigRational,
    b: BigRational,
}

impl RationalCurve {
    fn new(a: BigRational, b: BigRational) -> Result<Self, String> {
        let curve = Self { a, b };
        let discriminant =
            BigRational::from_integer(BigInt::from(4)) * &curve.a * &curve.a * &curve.a
                + BigRational::from_integer(BigInt::from(27)) * &curve.b * &curve.b;
        if discriminant.is_zero() {
            return Err("singular rational short-Weierstrass curve".into());
        }
        Ok(curve)
    }

    fn on_curve(&self, point: &RationalPoint) -> bool {
        match point {
            RationalPoint::Infinity => true,
            RationalPoint::Affine(x, y) => y * y == x * x * x + &self.a * x + &self.b,
        }
    }

    fn negate(&self, point: &RationalPoint) -> RationalPoint {
        match point {
            RationalPoint::Infinity => RationalPoint::Infinity,
            RationalPoint::Affine(x, y) => RationalPoint::Affine(x.clone(), -y),
        }
    }

    fn add(
        &self,
        left: &RationalPoint,
        right: &RationalPoint,
        work: &mut MwWork,
    ) -> Result<RationalPoint, String> {
        work.global_group_ops += 1;
        match (left, right) {
            (RationalPoint::Infinity, point) | (point, RationalPoint::Infinity) => {
                Ok(point.clone())
            }
            (RationalPoint::Affine(x1, y1), RationalPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 + y2 == BigRational::zero() {
                        return Ok(RationalPoint::Infinity);
                    }
                    if y1 != y2 {
                        return Err("equal-x distinct points are not inverses".into());
                    }
                    if y1.is_zero() {
                        return Ok(RationalPoint::Infinity);
                    }
                    let slope = (BigRational::from_integer(BigInt::from(3)) * x1 * x1 + &self.a)
                        / (BigRational::from_integer(BigInt::from(2)) * y1);
                    let x3 = &slope * &slope - BigRational::from_integer(BigInt::from(2)) * x1;
                    let y3 = &slope * (x1 - &x3) - y1;
                    return Ok(RationalPoint::Affine(x3, y3));
                }
                let slope = (y2 - y1) / (x2 - x1);
                let x3 = &slope * &slope - x1 - x2;
                let y3 = &slope * (x1 - &x3) - y1;
                Ok(RationalPoint::Affine(x3, y3))
            }
        }
    }

    fn scalar_mul(
        &self,
        scalar: i64,
        point: &RationalPoint,
        work: &mut MwWork,
    ) -> Result<RationalPoint, String> {
        if scalar == 0 {
            return Ok(RationalPoint::Infinity);
        }
        let mut addend = if scalar < 0 {
            self.negate(point)
        } else {
            point.clone()
        };
        let mut k = scalar.unsigned_abs();
        let mut acc = RationalPoint::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(&acc, &addend, work)?;
            }
            k >>= 1;
            if k > 0 {
                addend = self.add(&addend, &addend, work)?;
            }
        }
        Ok(acc)
    }

    fn relation_is_zero(
        &self,
        coefficients: &[i64],
        points: &[RationalPoint],
        work: &mut MwWork,
    ) -> Result<bool, String> {
        let mut acc = RationalPoint::Infinity;
        for (&coefficient, point) in coefficients.iter().zip(points) {
            if coefficient == 0 {
                continue;
            }
            let term = self.scalar_mul(coefficient, point, work)?;
            acc = self.add(&acc, &term, work)?;
        }
        Ok(acc == RationalPoint::Infinity)
    }

    fn plane_cubic(&self) -> Vec<BigInt> {
        let scale = self.a.denom().lcm(self.b.denom());
        let a = (&self.a * &scale).to_integer();
        let b = (&self.b * &scale).to_integer();
        vec![
            scale.clone(),
            BigInt::zero(),
            BigInt::zero(),
            BigInt::zero(),
            BigInt::zero(),
            BigInt::zero(),
            -scale,
            a,
            BigInt::zero(),
            b,
        ]
    }
}

fn ensure_cm_admission(curve: &RationalCurve) -> Result<(), String> {
    if curve.a.is_zero() {
        return Err("unhandled CM curve with j=0 is refused for honest residual admission".into());
    }
    if curve.b.is_zero() {
        return Err(
            "unhandled CM curve with j=1728 is refused for honest residual admission".into(),
        );
    }
    Ok(())
}

fn projective_point(point: &RationalPoint) -> Result<PlaneCubicPoint, String> {
    let (x, y) = point
        .coordinates()
        .ok_or("infinity cannot be a selected affine point")?;
    let z = x.denom().lcm(y.denom());
    let mut coordinates = [(x * &z).to_integer(), (y * &z).to_integer(), z.clone()];
    let gcd = coordinates[0].gcd(&coordinates[1]).gcd(&coordinates[2]);
    if gcd > BigInt::one() {
        for coordinate in &mut coordinates {
            *coordinate /= &gcd;
        }
    }
    PlaneCubicPoint::new(coordinates)
}

fn log_abs(value: &BigInt) -> f64 {
    if value.is_zero() {
        return f64::NEG_INFINITY;
    }
    let bits = value.bits();
    if bits <= 1000 {
        return value.abs().to_f64().unwrap_or(f64::INFINITY).ln();
    }
    let shift = bits - 53;
    let prefix = (value.abs() >> shift).to_f64().unwrap_or(f64::INFINITY);
    prefix.ln() + shift as f64 * std::f64::consts::LN_2
}

fn weil_height(point: &RationalPoint) -> f64 {
    match point {
        RationalPoint::Infinity => 0.0,
        RationalPoint::Affine(x, _) => log_abs(x.numer()).max(log_abs(x.denom())),
    }
}

fn approximate_height(
    curve: &RationalCurve,
    point: &RationalPoint,
    duplications: u32,
    work: &mut MwWork,
    invocation: &MwInvocation,
) -> Result<f64, String> {
    let Some((x, y)) = point.coordinates() else {
        return Ok(0.0);
    };
    if y.is_zero() {
        return Ok(0.0);
    }
    let mut x = x.clone();
    for _ in 0..duplications {
        invocation.check(work, 0)?;
        let numerator = &x * &x * &x * &x
            - BigRational::from_integer(BigInt::from(2)) * &curve.a * &x * &x
            - BigRational::from_integer(BigInt::from(8)) * &curve.b * &x
            + &curve.a * &curve.a;
        let denominator =
            BigRational::from_integer(BigInt::from(4)) * (&x * &x * &x + &curve.a * &x + &curve.b);
        if denominator.is_zero() {
            return Ok(0.0);
        }
        x = numerator / denominator;
        work.height_duplications += 1;
    }
    let multiple = RationalPoint::Affine(x, BigRational::zero());
    let height = weil_height(&multiple) / 4f64.powi(duplications as i32);
    if height.is_finite() {
        Ok(height)
    } else {
        Err("non-finite numerical canonical height".into())
    }
}

fn height_gram(
    curve: &RationalCurve,
    points: &[RationalPoint],
    duplications: u32,
    work: &mut MwWork,
    invocation: &MwInvocation,
) -> Result<Vec<Vec<f64>>, String> {
    let mut heights = Vec::with_capacity(points.len());
    work.height_pairings += points.len() as u64;
    for point in points {
        heights.push(approximate_height(
            curve,
            point,
            duplications,
            work,
            invocation,
        )?);
    }
    let mut gram = vec![vec![0.0; points.len()]; points.len()];
    for i in 0..points.len() {
        gram[i][i] = heights[i];
        for j in i + 1..points.len() {
            work.height_pairings += 1;
            let sum_height = approximate_height(
                curve,
                &curve.add(&points[i], &points[j], work)?,
                duplications,
                work,
                invocation,
            )?;
            let pairing = (sum_height - heights[i] - heights[j]) / 2.0;
            gram[i][j] = pairing;
            gram[j][i] = pairing;
        }
    }
    Ok(gram)
}

fn solve_real_system(matrix: &[Vec<f64>], rhs: &[f64]) -> Option<Vec<f64>> {
    let n = rhs.len();
    if n == 0 || matrix.len() != n || matrix.iter().any(|row| row.len() != n) {
        return None;
    }
    let mut augmented = matrix.to_vec();
    for (row, value) in augmented.iter_mut().zip(rhs) {
        row.push(*value);
    }
    for column in 0..n {
        let pivot = (column..n).max_by(|&left, &right| {
            augmented[left][column]
                .abs()
                .total_cmp(&augmented[right][column].abs())
        })?;
        if augmented[pivot][column].abs() < 1e-12 {
            return None;
        }
        augmented.swap(column, pivot);
        let divisor = augmented[column][column];
        for entry in &mut augmented[column][column..=n] {
            *entry /= divisor;
        }
        let pivot_row = augmented[column].clone();
        for row in 0..n {
            if row == column {
                continue;
            }
            let factor = augmented[row][column];
            for entry in column..=n {
                augmented[row][entry] -= factor * pivot_row[entry];
            }
        }
    }
    Some(augmented.into_iter().map(|row| row[n]).collect())
}

fn rational_reconstruct(value: f64, denominator_bound: i64) -> Option<(i64, i64)> {
    if !value.is_finite() || denominator_bound <= 0 {
        return None;
    }
    let sign = if value < 0.0 { -1 } else { 1 };
    let mut remainder = value.abs();
    let (mut p_previous, mut q_previous) = (0i128, 1i128);
    let (mut p_current, mut q_current) = (1i128, 0i128);
    for _ in 0..40 {
        let integer = remainder.floor();
        if integer > i64::MAX as f64 {
            return None;
        }
        let a = integer as i128;
        let p = a * p_current + p_previous;
        let q = a * q_current + q_previous;
        if q > denominator_bound as i128 || p.unsigned_abs() > i64::MAX as u128 {
            break;
        }
        if q > 0 {
            let approximation = sign as i128 * p;
            let reconstructed = approximation as f64 / q as f64;
            if (value - reconstructed).abs() <= 1e-3 {
                return Some((sign * p as i64, q as i64));
            }
        }
        p_previous = p_current;
        q_previous = q_current;
        p_current = p;
        q_current = q;
        let fractional = remainder - integer;
        if fractional.abs() < 1e-12 {
            break;
        }
        remainder = fractional.recip();
    }
    None
}

fn canonicalize_relation(mut coefficients: Vec<i64>) -> Option<Vec<i64>> {
    let mut gcd = 0i64;
    for &coefficient in &coefficients {
        gcd = gcd.gcd(&coefficient.abs());
    }
    if gcd == 0 {
        return None;
    }
    if gcd > 1 {
        for coefficient in &mut coefficients {
            *coefficient /= gcd;
        }
    }
    if coefficients.iter().find(|&&value| value != 0)? < &0 {
        for coefficient in &mut coefficients {
            *coefficient = -*coefficient;
        }
    }
    Some(coefficients)
}

fn height_completion(
    curve: &RationalCurve,
    points: &[RationalPoint],
    gram: &[Vec<f64>],
    config: &MwBasisConfig,
    work: &mut MwWork,
    invocation: &MwInvocation,
) -> Result<(Vec<usize>, Vec<MwHeightProposal>, Vec<Vec<i64>>), String> {
    let mut basis: Vec<usize> = Vec::new();
    let mut proposals = Vec::new();
    let mut exact_relations = Vec::new();
    for index in 0..points.len() {
        invocation.check(work, 0)?;
        if basis.is_empty() {
            if gram[index][index].abs() <= config.height_residual_tolerance {
                let coefficients = std::iter::once(1)
                    .chain(std::iter::repeat_n(0, points.len() - 1))
                    .collect::<Vec<_>>();
                let exact = curve.relation_is_zero(&coefficients, points, work)?;
                work.rational_cert_checks += 1;
                if exact {
                    exact_relations.push(coefficients.clone());
                }
                proposals.push(MwHeightProposal {
                    coefficients,
                    residual: gram[index][index],
                    exact,
                });
                continue;
            }
            basis.push(index);
            continue;
        }
        let matrix = basis
            .iter()
            .map(|&row| basis.iter().map(|&column| gram[row][column]).collect())
            .collect::<Vec<Vec<_>>>();
        let rhs = basis
            .iter()
            .map(|&row| gram[row][index])
            .collect::<Vec<_>>();
        work.height_basis_solves += 1;
        let Some(coordinates) = solve_real_system(&matrix, &rhs) else {
            basis.push(index);
            continue;
        };
        let residual = gram[index][index]
            - coordinates
                .iter()
                .zip(&rhs)
                .map(|(left, right)| left * right)
                .sum::<f64>();
        if residual.abs() > config.height_residual_tolerance {
            basis.push(index);
            continue;
        }
        work.height_rational_reconstructions += coordinates.len() as u64;
        let reconstructed = coordinates
            .iter()
            .map(|&value| rational_reconstruct(value, config.height_rational_denominator_bound))
            .collect::<Option<Vec<_>>>();
        let Some(rationals) = reconstructed else {
            basis.push(index);
            continue;
        };
        let mut common = 1i64;
        for &(_, denominator) in &rationals {
            let gcd = common.gcd(&denominator);
            common = common
                .checked_mul(denominator / gcd)
                .ok_or("height denominator overflow")?;
        }
        let mut coefficients = vec![0i64; points.len()];
        let mut overflow = false;
        for (&basis_index, &(numerator, denominator)) in basis.iter().zip(&rationals) {
            let multiplier = common / denominator;
            match numerator
                .checked_mul(multiplier)
                .and_then(|value| value.checked_neg())
            {
                Some(value) => coefficients[basis_index] = value,
                None => overflow = true,
            }
        }
        coefficients[index] = common;
        if overflow {
            basis.push(index);
            continue;
        }
        let Some(canonical) = canonicalize_relation(coefficients) else {
            continue;
        };
        let exact = curve.relation_is_zero(&canonical, points, work)?;
        work.rational_cert_checks += 1;
        if exact {
            exact_relations.push(canonical.clone());
        }
        proposals.push(MwHeightProposal {
            coefficients: canonical,
            residual,
            exact,
        });
    }
    let generators = exact_relations.clone();
    let mut seen = generators.iter().cloned().collect::<HashSet<_>>();
    for left in 0..generators.len() {
        for right in left + 1..generators.len() {
            for sign in [1i64, -1i64] {
                invocation.check(work, 0)?;
                let candidate = generators[left]
                    .iter()
                    .zip(&generators[right])
                    .map(|(&a, &b)| a + sign * b)
                    .collect::<Vec<_>>();
                let Some(canonical) = canonicalize_relation(candidate) else {
                    continue;
                };
                if !seen.insert(canonical.clone()) {
                    continue;
                }
                let exact = curve.relation_is_zero(&canonical, points, work)?;
                work.rational_cert_checks += 1;
                if exact {
                    exact_relations.push(canonical.clone());
                }
                proposals.push(MwHeightProposal {
                    coefficients: canonical,
                    residual: 0.0,
                    exact,
                });
            }
        }
    }
    Ok((basis, proposals, exact_relations))
}

fn perfect_square_rational(value: &BigRational) -> Option<BigRational> {
    if value.is_zero() {
        return Some(BigRational::zero());
    }
    if value < &BigRational::zero() {
        return None;
    }
    let numerator = value.numer().sqrt();
    let denominator = value.denom().sqrt();
    if &numerator * &numerator == *value.numer() && &denominator * &denominator == *value.denom() {
        Some(BigRational::new(numerator, denominator))
    } else {
        None
    }
}

fn enumerate_points(
    curve: &RationalCurve,
    generator: &RationalPoint,
    target: &RationalPoint,
    config: &MwBasisConfig,
    work: &mut MwWork,
    invocation: &MwInvocation,
) -> Result<Vec<RationalPoint>, String> {
    let mut points = vec![generator.clone(), target.clone()];
    let mut seen = points
        .iter()
        .map(|point| point.serialize())
        .collect::<Result<HashSet<_>, _>>()?;
    'denominators: for denominator in 1..=config.max_x_denominator {
        for numerator_abs in 0..=config.max_x_numerator_abs {
            for numerator in -numerator_abs..=numerator_abs {
                if numerator.unsigned_abs().gcd(&(denominator as u64)) != 1 {
                    continue;
                }
                invocation.check(work, 0)?;
                let x = BigRational::new(BigInt::from(numerator), BigInt::from(denominator));
                work.rational_x_evaluations += 1;
                work.rational_square_tests += 1;
                let rhs = &x * &x * &x + &curve.a * &x + &curve.b;
                let Some(y) = perfect_square_rational(&rhs) else {
                    continue;
                };
                for point_y in [y.clone(), -y] {
                    if point_y.is_zero() && !seen.is_empty() {
                        let point = RationalPoint::affine(x.clone(), point_y.clone());
                        if seen.contains(&point.serialize()?) {
                            continue;
                        }
                    }
                    let point = RationalPoint::affine(x.clone(), point_y);
                    if seen.insert(point.serialize()?) {
                        points.push(point);
                        if points.len() == config.max_points {
                            break 'denominators;
                        }
                    }
                }
            }
        }
    }
    Ok(points)
}

fn direct_relation_classification(coefficients: &[i64], points: &[RationalPoint]) -> String {
    let support = coefficients
        .iter()
        .enumerate()
        .filter_map(|(index, &value)| (value != 0).then_some((index, value)))
        .collect::<Vec<_>>();
    if support.len() == 1 {
        return "torsion".into();
    }
    if support.len() == 2
        && support[0].1.abs() == 1
        && support[1].1.abs() == 1
        && support[0].1 == support[1].1
        && points[support[0].0]
            == RationalPoint::Affine(
                points[support[1].0].coordinates().unwrap().0.clone(),
                -points[support[1].0].coordinates().unwrap().1,
            )
    {
        return "negation".into();
    }
    let degree = coefficients
        .iter()
        .map(|value| value.unsigned_abs())
        .sum::<u64>();
    if degree == 3 {
        return "line-or-known-group-sum".into();
    }
    let positive = coefficients.iter().all(|&value| value >= 0);
    if positive && degree == 6 {
        return "conic".into();
    }
    "residual".into()
}

fn exact_rref(
    mut rows: Vec<Vec<BigRational>>,
    columns: usize,
    work: &mut MwWork,
    invocation: &MwInvocation,
) -> Result<Vec<Vec<BigRational>>, String> {
    let mut rank = 0usize;
    for column in 0..columns {
        invocation.check(work, 0)?;
        let Some(pivot) = (rank..rows.len()).find(|&row| !rows[row][column].is_zero()) else {
            continue;
        };
        rows.swap(rank, pivot);
        let divisor = rows[rank][column].clone();
        for entry in &mut rows[rank][column..] {
            *entry /= &divisor;
        }
        let pivot_row = rows[rank].clone();
        for row in 0..rows.len() {
            invocation.check(work, 0)?;
            if row == rank || rows[row][column].is_zero() {
                continue;
            }
            let factor = rows[row][column].clone();
            for entry in column..columns {
                rows[row][entry] -= &factor * &pivot_row[entry];
            }
        }
        rank += 1;
    }
    rows.truncate(rank);
    Ok(rows)
}

fn relation_rationals(coefficients: &[i64]) -> Vec<BigRational> {
    coefficients
        .iter()
        .map(|&value| BigRational::from_integer(BigInt::from(value)))
        .collect()
}

fn tautology_basis(
    curve: &RationalCurve,
    points: &[RationalPoint],
    certified: &[Vec<i64>],
    work: &mut MwWork,
    invocation: &MwInvocation,
) -> Result<Vec<Vec<BigRational>>, String> {
    let mut rows = Vec::new();
    for left in 0..points.len() {
        for right in left + 1..points.len() {
            if points[left] == curve.negate(&points[right]) {
                let mut row = vec![BigRational::zero(); points.len()];
                row[left] = BigRational::one();
                row[right] = BigRational::one();
                rows.push(row);
            }
        }
    }
    for left in 0..points.len() {
        work.rational_cert_checks += 1;
        if curve.relation_is_zero(&[3], std::slice::from_ref(&points[left]), work)? {
            let mut row = vec![BigRational::zero(); points.len()];
            row[left] = BigRational::from_integer(BigInt::from(3));
            rows.push(row);
        }
        for right in 0..points.len() {
            invocation.check(work, 0)?;
            if left == right {
                continue;
            }
            for (left_coefficient, right_coefficient) in [(2, 1), (2, -1), (-2, 1), (-2, -1)] {
                let mut coefficients = vec![0i64; points.len()];
                coefficients[left] = left_coefficient;
                coefficients[right] = right_coefficient;
                work.rational_cert_checks += 1;
                if !curve.relation_is_zero(&coefficients, points, work)? {
                    continue;
                }
                rows.push(relation_rationals(&coefficients));
            }
        }
    }
    for first in 0..points.len() {
        for second in first + 1..points.len() {
            for third in second + 1..points.len() {
                invocation.check(work, 0)?;
                for (sign_first, sign_second, sign_third) in
                    [(1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1)]
                {
                    let signs = [sign_first, sign_second, sign_third];
                    let selected = [&points[first], &points[second], &points[third]];
                    let signed = selected
                        .iter()
                        .zip(signs)
                        .map(|(point, sign)| curve.scalar_mul(sign, point, work))
                        .collect::<Result<Vec<_>, _>>()?;
                    work.rational_cert_checks += 1;
                    if !curve.relation_is_zero(&[1, 1, 1], &signed, work)? {
                        continue;
                    }
                    let mut row = vec![BigRational::zero(); points.len()];
                    row[first] = BigRational::from_integer(BigInt::from(sign_first));
                    row[second] = BigRational::from_integer(BigInt::from(sign_second));
                    row[third] = BigRational::from_integer(BigInt::from(sign_third));
                    rows.push(row);
                }
            }
        }
    }
    for coefficients in certified {
        let positive = coefficients.iter().all(|&value| value >= 0);
        let degree = coefficients
            .iter()
            .map(|value| value.unsigned_abs())
            .sum::<u64>();
        if positive && degree == 6 {
            rows.push(relation_rationals(coefficients));
        }
    }
    exact_rref(rows, points.len(), work, invocation)
}

fn reduce_modulo_tautologies(coefficients: &[i64], basis: &[Vec<BigRational>]) -> Vec<BigRational> {
    let mut reduced = relation_rationals(coefficients);
    for row in basis {
        let Some(pivot) = row.iter().position(|entry| !entry.is_zero()) else {
            continue;
        };
        if reduced[pivot].is_zero() {
            continue;
        }
        let factor = reduced[pivot].clone();
        for (entry, basis_entry) in reduced.iter_mut().zip(row) {
            *entry -= &factor * basis_entry;
        }
    }
    if let Some(first) = reduced.iter().find(|entry| !entry.is_zero()).cloned() {
        for entry in &mut reduced {
            *entry /= &first;
        }
    }
    reduced
}

fn reduce_rational(value: &BigRational, modulus: &BigInt) -> Result<BigInt, String> {
    let denominator = value.denom().mod_floor(modulus);
    let extended = denominator.extended_gcd(modulus);
    if extended.gcd != BigInt::one() {
        return Err("rational coordinate has noninvertible reduction denominator".into());
    }
    Ok((value.numer().mod_floor(modulus) * extended.x).mod_floor(modulus))
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum FinitePoint {
    Infinity,
    Affine(BigInt, BigInt),
}

#[derive(Clone, Debug)]
struct FiniteCurve {
    modulus: BigInt,
    a: BigInt,
    b: BigInt,
}

impl FiniteCurve {
    fn on_curve(&self, point: &FinitePoint) -> bool {
        match point {
            FinitePoint::Infinity => true,
            FinitePoint::Affine(x, y) => {
                y * y % &self.modulus
                    == (x * x * x + &self.a * x + &self.b).mod_floor(&self.modulus)
            }
        }
    }

    fn inverse(&self, value: &BigInt) -> Option<BigInt> {
        let extended = value.mod_floor(&self.modulus).extended_gcd(&self.modulus);
        (extended.gcd == BigInt::one()).then(|| extended.x.mod_floor(&self.modulus))
    }

    fn add(
        &self,
        left: &FinitePoint,
        right: &FinitePoint,
        operations: &mut u64,
    ) -> Result<FinitePoint, String> {
        *operations += 1;
        match (left, right) {
            (FinitePoint::Infinity, point) | (point, FinitePoint::Infinity) => Ok(point.clone()),
            (FinitePoint::Affine(x1, y1), FinitePoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if (y1 + y2).mod_floor(&self.modulus).is_zero() {
                        return Ok(FinitePoint::Infinity);
                    }
                    let slope = ((BigInt::from(3) * x1 * x1 + &self.a).mod_floor(&self.modulus)
                        * self
                            .inverse(&(BigInt::from(2) * y1))
                            .ok_or("zero doubling slope")?)
                    .mod_floor(&self.modulus);
                    let x3 = (&slope * &slope - BigInt::from(2) * x1).mod_floor(&self.modulus);
                    let y3 = (&slope * (x1 - &x3) - y1).mod_floor(&self.modulus);
                    return Ok(FinitePoint::Affine(x3, y3));
                }
                let slope = ((y2 - y1).mod_floor(&self.modulus)
                    * self.inverse(&(x2 - x1)).ok_or("zero secant slope")?)
                .mod_floor(&self.modulus);
                let x3 = (&slope * &slope - x1 - x2).mod_floor(&self.modulus);
                let y3 = (&slope * (x1 - &x3) - y1).mod_floor(&self.modulus);
                Ok(FinitePoint::Affine(x3, y3))
            }
        }
    }

    fn scalar_mul(
        &self,
        scalar: &BigInt,
        point: &FinitePoint,
        operations: &mut u64,
    ) -> Result<FinitePoint, String> {
        let mut k = scalar.clone();
        let mut addend = point.clone();
        if k.is_negative() {
            k = -k;
            if let FinitePoint::Affine(x, y) = addend {
                addend = FinitePoint::Affine(x, -y);
            }
        }
        let mut acc = FinitePoint::Infinity;
        while !k.is_zero() {
            if k.is_odd() {
                acc = self.add(&acc, &addend, operations)?;
            }
            k >>= 1;
            if !k.is_zero() {
                addend = self.add(&addend, &addend, operations)?;
            }
        }
        Ok(acc)
    }
}

fn parse_decimal(value: &str, name: &str) -> Result<BigInt, String> {
    value
        .parse::<BigInt>()
        .map_err(|_| format!("invalid decimal {name}: {value:?}"))
}

fn parse_source(
    config: &MwBasisConfig,
    invocation: &MwInvocation,
) -> Result<(FiniteCurve, FinitePoint, BigInt, u64), String> {
    invocation.check(&MwWork::default(), 0)?;
    let modulus = parse_decimal(&config.modulus, "modulus")?;
    let order = parse_decimal(&config.subgroup_order, "subgroup_order")?;
    if modulus <= BigInt::from(3) || order <= BigInt::from(3) {
        return Err("modulus and subgroup order must exceed three".into());
    }
    if !is_probable_prime(modulus.magnitude()) || !is_probable_prime(order.magnitude()) {
        return Err("this exact finite control requires prime field and subgroup orders".into());
    }
    invocation.check(
        &MwWork {
            setup_checks: 4,
            ..MwWork::default()
        },
        0,
    )?;
    let curve = FiniteCurve {
        a: parse_decimal(&config.a, "a")?.mod_floor(&modulus),
        b: parse_decimal(&config.b, "b")?.mod_floor(&modulus),
        modulus,
    };
    let discriminant = (BigInt::from(4) * &curve.a * &curve.a * &curve.a
        + BigInt::from(27) * &curve.b * &curve.b)
        .mod_floor(&curve.modulus);
    if discriminant.is_zero() {
        return Err("source Weierstrass curve is singular".into());
    }
    let generator = FinitePoint::Affine(
        parse_decimal(&config.generator[0], "generator.x")?.mod_floor(&curve.modulus),
        parse_decimal(&config.generator[1], "generator.y")?.mod_floor(&curve.modulus),
    );
    if !curve.on_curve(&generator) {
        return Err("generator is not on the source curve".into());
    }
    let mut operations = 0;
    if curve.scalar_mul(&order, &generator, &mut operations)? != FinitePoint::Infinity {
        return Err("generator is not in the declared subgroup".into());
    }
    invocation.check(
        &MwWork {
            setup_checks: 4,
            source_group_ops: operations,
            ..MwWork::default()
        },
        0,
    )?;
    Ok((curve, generator, order, operations))
}

fn unique_modular_solution(
    relations: &[MwRelation],
    auxiliary_count: usize,
    order: &BigInt,
    work: &mut MwWork,
    invocation: Option<&MwInvocation>,
) -> Result<(Option<BigInt>, usize), String> {
    let columns = auxiliary_count + 1;
    if let Some(invocation) = invocation {
        invocation.check(work, 0)?;
    }
    let mut matrix = relations
        .iter()
        .map(|relation| {
            let mut row = Vec::with_capacity(columns + 1);
            row.push(parse_decimal(
                &relation.target_coefficient,
                "target coefficient",
            )?);
            row.extend(
                relation
                    .auxiliary_coefficients
                    .iter()
                    .map(|&value| BigInt::from(value)),
            );
            row.push(BigInt::zero());
            Ok(row)
        })
        .collect::<Result<Vec<_>, String>>()?;
    for (row, relation) in matrix.iter_mut().zip(relations) {
        let generator_coefficient = relation
            .coefficients
            .first()
            .copied()
            .ok_or("empty relation")?;
        row[columns] = BigInt::from(-generator_coefficient).mod_floor(order);
        for entry in &mut row[..columns] {
            *entry = entry.mod_floor(order);
        }
    }
    let mut rank = 0usize;
    let mut pivots = vec![None; columns];
    for column in 0..columns {
        if let Some(invocation) = invocation {
            invocation.check(work, 0)?;
        }
        let Some(pivot) = (rank..matrix.len()).find(|&row| !matrix[row][column].is_zero()) else {
            continue;
        };
        matrix.swap(rank, pivot);
        let extended = matrix[rank][column].extended_gcd(order);
        if extended.gcd != BigInt::one() {
            return Err("noninvertible pivot modulo prime subgroup order".into());
        }
        let inverse = extended.x.mod_floor(order);
        for entry in &mut matrix[rank][column..=columns] {
            *entry = (&*entry * &inverse).mod_floor(order);
            work.modular_rref_ops += 1;
        }
        let pivot_row = matrix[rank].clone();
        for row in 0..matrix.len() {
            if let Some(invocation) = invocation {
                invocation.check(work, 0)?;
            }
            if row == rank || matrix[row][column].is_zero() {
                continue;
            }
            let factor = matrix[row][column].clone();
            for entry in column..=columns {
                matrix[row][entry] =
                    (&matrix[row][entry] - &factor * &pivot_row[entry]).mod_floor(order);
                work.modular_rref_ops += 1;
            }
        }
        pivots[column] = Some(rank);
        rank += 1;
    }
    for row in &matrix {
        if row[..columns].iter().all(Zero::is_zero) && !row[columns].is_zero() {
            return Err("inconsistent certified modular relation system".into());
        }
    }
    if rank != columns {
        return Ok((None, rank));
    }
    let solution = pivots[0].map(|row| matrix[row][columns].clone());
    Ok((solution, rank))
}

fn analyze_target(
    config: &MwBasisConfig,
    source: &FiniteCurve,
    generator: &FinitePoint,
    order: &BigInt,
    target: &FinitePoint,
    work: &mut MwWork,
    invocation: &MwInvocation,
) -> Result<MwTargetReport, String> {
    invocation.check(work, 0)?;
    let FinitePoint::Affine(generator_x, generator_y) = generator else {
        return Err("generator must be affine".into());
    };
    let FinitePoint::Affine(target_x, target_y) = target else {
        return Err("coordinate control requires an affine target".into());
    };
    if !source.on_curve(target) {
        return Err("target is not on the source curve".into());
    }
    let mut target_order_operations = 0;
    if source.scalar_mul(order, target, &mut target_order_operations)? != FinitePoint::Infinity {
        return Err("target is not in the declared subgroup".into());
    }
    work.global_curve_checks += 2;
    work.source_group_ops += target_order_operations;
    if target_x == generator_x {
        if target_y == generator_y {
            return Ok(MwTargetReport::forced(
                [target_x.to_string(), target_y.to_string()],
                "known-group-sum-Q=G",
                BigInt::one(),
                order,
                source.a.to_string(),
                source.b.to_string(),
                work.clone(),
            ));
        }
        if (target_y + generator_y)
            .mod_floor(&source.modulus)
            .is_zero()
        {
            return Ok(MwTargetReport::forced(
                [target_x.to_string(), target_y.to_string()],
                "known-group-sum-Q=-G",
                order - BigInt::one(),
                order,
                source.a.to_string(),
                source.b.to_string(),
                work.clone(),
            ));
        }
        return Err("target shares generator x but is neither generator nor its negation".into());
    }

    let gx = BigRational::from_integer(generator_x.clone());
    let gy = BigRational::from_integer(generator_y.clone());
    let qx = BigRational::from_integer(target_x.clone());
    let qy = BigRational::from_integer(target_y.clone());
    let generator_constant = &gy * &gy - &gx * &gx * &gx;
    let numerator = &qy * &qy - &qx * &qx * &qx - &generator_constant;
    let denominator = &qx - &gx;
    let a = numerator / denominator;
    let b = &generator_constant - &a * &gx;
    let curve = RationalCurve::new(a, b)?;
    ensure_cm_admission(&curve)?;
    let reduced_a = reduce_rational(&curve.a, &source.modulus)?;
    let reduced_b = reduce_rational(&curve.b, &source.modulus)?;
    if reduced_a != source.a || reduced_b != source.b {
        return Err("target-dependent global curve does not reduce to the source curve".into());
    }
    let global_generator = RationalPoint::affine(gx, gy);
    let global_target = RationalPoint::affine(qx, qy);
    if !curve.on_curve(&global_generator) || !curve.on_curve(&global_target) {
        return Err("constructed generator or target is not on the global curve".into());
    }

    work.global_curve_checks += 4;
    work.coordinate_reductions += 2;
    let points = enumerate_points(
        &curve,
        &global_generator,
        &global_target,
        config,
        work,
        invocation,
    )?;
    for point in &points {
        let (x, y) = point.coordinates().ok_or("retained infinity")?;
        let reduced = FinitePoint::Affine(
            reduce_rational(x, &source.modulus)?,
            reduce_rational(y, &source.modulus)?,
        );
        work.coordinate_reductions += 2;
        if !source.on_curve(&reduced) {
            return Err("retained global point does not reduce to the source curve".into());
        }
        if source.scalar_mul(order, &reduced, &mut work.source_group_ops)? != FinitePoint::Infinity
        {
            return Err("retained global point reduces outside the declared subgroup".into());
        }
    }
    let gram = height_gram(
        &curve,
        &points,
        config.height_duplications,
        work,
        invocation,
    )?;
    let (basis, proposals, mut exact) =
        height_completion(&curve, &points, &gram, config, work, invocation)?;

    let coefficients = curve.plane_cubic();
    let projective = points
        .iter()
        .map(projective_point)
        .collect::<Result<Vec<_>, _>>()?;
    let mut auxiliary_operations = 0u64;
    let search = find_relations_modular_kernel_lll_with_checkpoint(
        &coefficients,
        &projective,
        [0, 1],
        config.num_aux_primes,
        config.max_coeff_abs,
        config.max_exact_checks,
        &mut |operations| {
            auxiliary_operations = operations;
            invocation.check(work, operations)
        },
    );
    work.aux_curve_group_ops += auxiliary_operations;
    work.relation_lll_calls += 1;
    let search = search?;
    work.rational_cert_checks += search.rational_cert_checks;
    exact.extend(
        search
            .certified_relations
            .into_iter()
            .map(|relation| relation.fixed_flex_scalars),
    );

    let canonical_exact = exact
        .iter()
        .filter_map(|coefficients| canonicalize_relation(coefficients.clone()))
        .collect::<Vec<_>>();
    let tautologies = tautology_basis(&curve, &points, &canonical_exact, work, invocation)?;
    let mut seen = HashSet::new();
    let mut relations = Vec::new();
    for (source_name, coefficients) in exact.iter().enumerate().map(|(index, coefficients)| {
        if index < proposals.iter().filter(|proposal| proposal.exact).count() {
            ("height-pairing", coefficients)
        } else {
            ("modular-kernel-lll", coefficients)
        }
    }) {
        let Some(canonical) = canonicalize_relation(coefficients.clone()) else {
            continue;
        };
        if !seen.insert(canonical.clone()) {
            continue;
        }
        work.rational_cert_checks += 1;
        if !curve.relation_is_zero(&canonical, &points, work)? {
            return Err("exact global relation replay failed".into());
        }
        invocation.check(work, 0)?;
        work.relation_classifications += 1;
        let direct_classification = direct_relation_classification(&canonical, &points);
        let quotient = reduce_modulo_tautologies(&canonical, &tautologies);
        let quotient_is_zero = quotient.iter().all(Zero::is_zero);
        let residual = direct_classification == "residual" && !quotient_is_zero;
        let classification = if direct_classification == "residual" && quotient_is_zero {
            "known-sum-closure".into()
        } else {
            direct_classification
        };
        relations.push(MwRelation {
            source: source_name.to_string(),
            target_coefficient: canonical[1].to_string(),
            auxiliary_coefficients: canonical[2..].to_vec(),
            quotient_coefficients: quotient.iter().map(ToString::to_string).collect(),
            coefficients: canonical,
            classification,
            residual,
        });
    }
    let residual = relations
        .iter()
        .filter(|relation| relation.residual)
        .cloned()
        .collect::<Vec<_>>();
    let (candidate, auxiliary_rank) =
        unique_modular_solution(&residual, points.len() - 2, order, work, Some(invocation))?;
    let mut verified = false;
    if let Some(value) = &candidate {
        invocation.check(work, 0)?;
        verified = source.scalar_mul(value, generator, &mut work.replay_group_ops)? == *target;
        invocation.check(work, 0)?;
        if !verified {
            return Err("recovered target logarithm failed independent [d]G=Q replay".into());
        }
    }
    work.finalize();
    Ok(MwTargetReport {
        target: [target_x.to_string(), target_y.to_string()],
        evaluator_scalar: None,
        scalar_agrees: None,
        forced_classification: None,
        curve_a: curve.a.to_string(),
        curve_b: curve.b.to_string(),
        points: points
            .iter()
            .map(RationalPoint::serialize)
            .collect::<Result<_, _>>()?,
        height_gram: gram,
        numerical_basis_indices: basis,
        height_proposals: proposals,
        relations,
        auxiliary_rank: Some(auxiliary_rank),
        recovered_discrete_log: candidate.map(|value| value.to_string()),
        verified,
        honest_positive: verified,
        error: None,
        resource_limit_exceeded: false,
        complete: true,
        work: work.clone(),
    })
}

pub fn analyze_mw_coordinate_target(
    config: &MwBasisConfig,
    target_coordinates: [String; 2],
) -> Result<MwTargetReport, String> {
    if config.max_points < 2
        || config.max_x_numerator_abs < 0
        || config.max_x_denominator <= 0
        || config.height_rational_denominator_bound <= 0
        || config.height_residual_tolerance < 0.0
        || config.num_aux_primes == 0
        || config.max_exact_checks == 0
    {
        return Err("invalid bounded-search configuration".into());
    }
    let invocation = MwInvocation::new(MwWork::default());
    let (source, generator, order, setup_operations) = parse_source(config, &invocation)?;
    let target = FinitePoint::Affine(
        parse_decimal(&target_coordinates[0], "target.x")?.mod_floor(&source.modulus),
        parse_decimal(&target_coordinates[1], "target.y")?.mod_floor(&source.modulus),
    );
    let mut work = MwWork {
        setup_checks: 4,
        source_group_ops: setup_operations,
        ..MwWork::default()
    };
    let mut report = analyze_target(
        config,
        &source,
        &generator,
        &order,
        &target,
        &mut work,
        &invocation,
    )?;
    report.work = work;
    report.work.finalize();
    Ok(report)
}

pub fn evaluate_mw_basis_control(config: &MwBasisConfig) -> Result<MwBasisReport, String> {
    let invocation_template = MwInvocation::new(MwWork::default());
    if config.max_points < 2
        || config.max_x_numerator_abs < 0
        || config.max_x_denominator <= 0
        || config.height_rational_denominator_bound <= 0
        || config.height_residual_tolerance < 0.0
        || config.num_aux_primes == 0
        || config.max_exact_checks == 0
    {
        return Err("invalid bounded-search configuration".into());
    }
    let (source, generator, order, setup_operations) = parse_source(config, &invocation_template)?;
    let Some(order_u64) = order.to_u64() else {
        return Err("exhaustive coordinate control requires a machine-sized subgroup order".into());
    };
    if order_u64 > 1024 {
        return Err("exhaustive coordinate control is capped at subgroup order 1024".into());
    }
    let mut targets = Vec::with_capacity(order_u64 as usize - 1);
    let mut total_work = MwWork {
        setup_checks: 4,
        source_group_ops: setup_operations,
        ..MwWork::default()
    };
    let mut resource_limit_exceeded = false;
    for scalar in 1..order_u64 {
        let mut invocation = invocation_template.clone();
        if invocation.check(&MwWork::default(), 0).is_err() {
            resource_limit_exceeded = true;
            break;
        }
        let target = source.scalar_mul(
            &BigInt::from(scalar),
            &generator,
            &mut total_work.source_group_ops,
        )?;
        invocation.completed_work = total_work.clone();
        let mut row_work = MwWork::default();
        let mut row = match analyze_target(
            config,
            &source,
            &generator,
            &order,
            &target,
            &mut row_work,
            &invocation,
        ) {
            Ok(row) => row,
            Err(error) => {
                let FinitePoint::Affine(x, y) = &target else {
                    return Err("non-affine exhaustive target".into());
                };
                MwTargetReport {
                    target: [x.to_string(), y.to_string()],
                    evaluator_scalar: Some(scalar.to_string()),
                    scalar_agrees: None,
                    forced_classification: None,
                    curve_a: String::new(),
                    curve_b: String::new(),
                    points: Vec::new(),
                    height_gram: Vec::new(),
                    numerical_basis_indices: Vec::new(),
                    height_proposals: Vec::new(),
                    relations: Vec::new(),
                    auxiliary_rank: None,
                    recovered_discrete_log: None,
                    verified: false,
                    honest_positive: false,
                    resource_limit_exceeded: error.starts_with("resource limit exceeded"),
                    complete: false,
                    error: Some(error),
                    work: row_work.clone(),
                }
            }
        };
        if row.error.is_none() {
            row.work = row_work;
        }
        row.work.finalize();
        row.evaluator_scalar = Some(scalar.to_string());
        if let Some(candidate) = &row.recovered_discrete_log {
            let candidate = parse_decimal(candidate, "recovered logarithm")?;
            let replay_operations_before = total_work.replay_group_ops;
            let replay =
                source.scalar_mul(&candidate, &generator, &mut total_work.replay_group_ops)?;
            let replay_operations = total_work.replay_group_ops - replay_operations_before;
            let agrees = replay == target && candidate == BigInt::from(scalar);
            row.scalar_agrees = Some(agrees);
            row.verified = agrees;
            if !agrees {
                row.error =
                    Some("evaluator-side scalar replay or scalar custody check failed".into());
                row.honest_positive = false;
            }
            if let Err(error) = invocation.check(&row.work, replay_operations) {
                row.error = Some(error);
                row.resource_limit_exceeded = true;
                row.complete = false;
                row.verified = false;
                row.honest_positive = false;
            }
        }
        let resource_stop = row.resource_limit_exceeded;
        total_work.add(&row.work);
        targets.push(row);
        if resource_stop {
            resource_limit_exceeded = true;
            break;
        }
    }
    let final_invocation = MwInvocation {
        completed_work: total_work.clone(),
        ..invocation_template
    };
    if final_invocation.check(&MwWork::default(), 0).is_err() {
        resource_limit_exceeded = true;
    }
    total_work.finalize();
    let forced_targets = targets
        .iter()
        .filter(|row| row.forced_classification.is_some())
        .count();
    let certified_residual_relations = targets
        .iter()
        .flat_map(|row| &row.relations)
        .filter(|relation| relation.residual)
        .count();
    let verified_recoveries = targets.iter().filter(|row| row.verified).count();
    let honest_positive_targets = targets
        .iter()
        .filter(|row| row.honest_positive && row.forced_classification.is_none())
        .count();
    let resource_stop_rows = targets
        .iter()
        .filter(|row| row.resource_limit_exceeded)
        .count();
    let non_resource_errors = targets
        .iter()
        .filter(|row| row.error.is_some() && !row.resource_limit_exceeded)
        .count();
    let errors =
        non_resource_errors + usize::from(resource_limit_exceeded || resource_stop_rows > 0);
    let complete = targets.len() as u64 == order_u64 - 1 && errors == 0 && !resource_limit_exceeded;
    let all_recoveries_replayed = targets
        .iter()
        .all(|row| row.recovered_discrete_log.is_none() || row.scalar_agrees == Some(true));
    Ok(MwBasisReport {
        schema: "mw-basis-completion/v1".into(),
        coordinate_input_only: true,
        targets_evaluated: targets.len(),
        forced_targets,
        certified_residual_relations,
        verified_recoveries,
        honest_positive_targets,
        errors,
        elapsed_milliseconds: invocation_template.started.elapsed().as_millis() as u64,
        resource_limit_exceeded,
        complete,
        all_recoveries_replayed,
        scope: "bounded target-dependent rational-lift and exact relation control; numerical heights are proposals only; no natural-yield, general-recovery or performance claim".into(),
        targets,
        work: total_work,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rational(value: i64) -> BigRational {
        BigRational::from_integer(BigInt::from(value))
    }

    fn point(x: i64, y: i64) -> RationalPoint {
        RationalPoint::affine(rational(x), rational(y))
    }

    fn p67_config() -> MwBasisConfig {
        serde_json::from_str(include_str!(
            "../../../research/mw_basis_completion_20261222/mw_basis_p67.json"
        ))
        .unwrap()
    }

    fn test_invocation() -> MwInvocation {
        MwInvocation::new(MwWork::default())
    }

    #[test]
    fn planted_height_completion_is_exact_and_rank_three_model_has_no_small_relation() {
        let curve = RationalCurve::new(rational(3), rational(5)).unwrap();
        let points = vec![point(1, 3), point(-1, -1), point(4, -9)];
        assert!(curve
            .relation_is_zero(&[-1, -1, 1], &points, &mut MwWork::default())
            .unwrap());
        let config = p67_config();
        assert_eq!(solve_real_system(&[vec![2.0]], &[4.0]), Some(vec![2.0]));
        assert_eq!(rational_reconstruct(2.0, 12), Some((2, 1)));
        let mut work = MwWork::default();
        let gram = height_gram(&curve, &points, 8, &mut work, &test_invocation()).unwrap();
        let (basis, proposals, exact) = height_completion(
            &curve,
            &points,
            &gram,
            &config,
            &mut work,
            &test_invocation(),
        )
        .unwrap();
        assert!(
            exact.contains(&vec![2, -1, 0]),
            "basis={basis:?} gram={gram:?} proposals={proposals:?} exact={exact:?}"
        );
        assert!(
            exact.contains(&vec![3, 0, -1]),
            "basis={basis:?} gram={gram:?} proposals={proposals:?} exact={exact:?}"
        );
        assert!(
            exact.contains(&vec![1, 1, -1]),
            "basis={basis:?} gram={gram:?} proposals={proposals:?} exact={exact:?}"
        );
        assert_eq!(basis.len(), 1);
        assert!(proposals.iter().any(|proposal| proposal.exact));

        let rank_three_curve =
            RationalCurve::new(rational(-7), rational(25) / rational(4)).unwrap();
        let rank_three_points = vec![
            RationalPoint::affine(rational(1), rational(1) / rational(2)),
            RationalPoint::affine(rational(2), rational(1) / rational(2)),
            RationalPoint::affine(rational(0), rational(5) / rational(2)),
        ];
        assert!(rank_three_points
            .iter()
            .all(|point| rank_three_curve.on_curve(point)));
        let gram = height_gram(
            &rank_three_curve,
            &rank_three_points,
            8,
            &mut work,
            &test_invocation(),
        )
        .unwrap();
        let (basis, _, exact) = height_completion(
            &rank_three_curve,
            &rank_three_points,
            &gram,
            &config,
            &mut work,
            &test_invocation(),
        )
        .unwrap();
        assert!(
            exact.is_empty(),
            "basis={basis:?} gram={gram:?} exact={exact:?}"
        );
        assert_eq!(basis.len(), 3);
    }

    #[test]
    fn exact_tautology_quotient_collapses_negation_and_tangent_closure() {
        let curve = RationalCurve::new(rational(3), rational(5)).unwrap();
        let points = vec![point(1, 3), point(4, -9), point(1, -3), point(4, 9)];
        let certified = vec![vec![1, 1, 1, 1], vec![1, -1, 1, -1]];
        let mut work = MwWork::default();
        let basis =
            tautology_basis(&curve, &points, &certified, &mut work, &test_invocation()).unwrap();
        for relation in &certified {
            let quotient = reduce_modulo_tautologies(relation, &basis);
            assert!(quotient.iter().all(Zero::is_zero), "{quotient:?}");
        }
        let residual_curve = RationalCurve::new(rational(-7), rational(10)).unwrap();
        let residual_points = vec![point(1, 2), point(2, 2), point(-1, 4), point(-1, -4)];
        let residual_basis = tautology_basis(
            &residual_curve,
            &residual_points,
            &[],
            &mut work,
            &test_invocation(),
        )
        .unwrap();
        assert_eq!(
            direct_relation_classification(&[2, 0, 1, 0], &residual_points),
            "line-or-known-group-sum"
        );
        let first = reduce_modulo_tautologies(&[2, 0, 1, 0], &residual_basis);
        let second = reduce_modulo_tautologies(&[4, 0, -1, -3], &residual_basis);
        assert!(first.iter().all(Zero::is_zero), "{first:?}");
        assert!(second.iter().all(Zero::is_zero), "{second:?}");

        let mut conic_points = residual_points;
        conic_points.push(point(2, 2));
        assert_eq!(
            direct_relation_classification(&[2, 1, 1, 1, 1], &conic_points),
            "conic"
        );
    }

    #[test]
    fn cm_models_are_refused_before_honest_residual_admission() {
        assert!(
            ensure_cm_admission(&RationalCurve::new(rational(0), rational(6)).unwrap()).is_err()
        );
        assert!(
            ensure_cm_admission(&RationalCurve::new(rational(6), rational(0)).unwrap()).is_err()
        );
        assert!(
            ensure_cm_admission(&RationalCurve::new(rational(-7), rational(10)).unwrap()).is_ok()
        );
    }

    #[test]
    fn same_quotient_different_target_rows_are_both_retained() {
        let mut work = MwWork::default();
        let quotient = vec!["1".into(), "0".into(), "0".into(), "-1/2".into()];
        let first = MwRelation {
            source: "test-first".into(),
            coefficients: vec![0, 0, 1],
            quotient_coefficients: quotient.clone(),
            classification: "residual".into(),
            residual: true,
            target_coefficient: "0".into(),
            auxiliary_coefficients: vec![1],
        };
        let second = MwRelation {
            source: "test-second".into(),
            coefficients: vec![0, 1, 1],
            quotient_coefficients: quotient,
            classification: "residual".into(),
            residual: true,
            target_coefficient: "1".into(),
            auxiliary_coefficients: vec![1],
        };
        let representatives = vec![first, second];
        assert_eq!(representatives.len(), 2);
        let (solution, rank) =
            unique_modular_solution(&representatives, 1, &BigInt::from(53), &mut work, None)
                .unwrap();
        assert_eq!(rank, 2);
        assert_eq!(solution, Some(BigInt::zero()));
    }

    #[test]
    fn unknown_auxiliary_logarithm_requires_a_determining_relation() {
        let mut work = MwWork::default();
        let order = BigInt::from(53);
        let relation = MwRelation {
            source: "test".into(),
            coefficients: vec![2, 3, 4],
            quotient_coefficients: Vec::new(),
            classification: "residual".into(),
            residual: true,
            target_coefficient: "3".into(),
            auxiliary_coefficients: vec![4],
        };
        let (solution, rank) =
            unique_modular_solution(&[relation.clone()], 1, &order, &mut work, None).unwrap();
        assert_eq!(solution, None);
        assert_eq!(rank, 1);
        let second = MwRelation {
            coefficients: vec![1, 0, 1],
            target_coefficient: "0".into(),
            auxiliary_coefficients: vec![1],
            ..relation
        };
        let (solution, rank) =
            unique_modular_solution(&[second], 1, &order, &mut work, None).unwrap();
        assert_eq!(rank, 1);
        assert_eq!(solution, None);
        let first = MwRelation {
            source: "test".into(),
            coefficients: vec![2, 3, 4],
            quotient_coefficients: Vec::new(),
            classification: "residual".into(),
            residual: true,
            target_coefficient: "3".into(),
            auxiliary_coefficients: vec![4],
        };
        let second = MwRelation {
            source: "test".into(),
            coefficients: vec![1, 0, 1],
            quotient_coefficients: Vec::new(),
            classification: "residual".into(),
            residual: true,
            target_coefficient: "0".into(),
            auxiliary_coefficients: vec![1],
        };
        let (solution, rank) =
            unique_modular_solution(&[first, second], 1, &order, &mut work, None).unwrap();
        assert_eq!(rank, 2);
        let value = solution.unwrap();
        assert_eq!(
            (BigInt::from(3) * &value + BigInt::from(4) * BigInt::from(52)).mod_floor(&order),
            BigInt::from(51)
        );
    }

    #[test]
    fn target_curve_has_exact_global_points_and_source_reduction() {
        let config = p67_config();
        let row = analyze_mw_coordinate_target(&config, ["4".into(), "58".into()]).unwrap();
        assert_eq!(
            reduce_rational(
                &row.curve_a.parse::<BigRational>().unwrap(),
                &BigInt::from(67)
            )
            .unwrap(),
            BigInt::from(3)
        );
        assert_eq!(
            reduce_rational(
                &row.curve_b.parse::<BigRational>().unwrap(),
                &BigInt::from(67)
            )
            .unwrap(),
            BigInt::from(5)
        );
        assert!(row.error.is_none());
        assert!(row.points.len() >= 2);
    }

    #[test]
    fn resource_limits_interrupt_per_target_work_and_forced_totals_reconcile() {
        let curve = RationalCurve::new(rational(-7), rational(10)).unwrap();
        let generator = point(1, 2);
        let target = point(2, 2);
        let mut invocation = test_invocation();
        invocation.max_operations = 1;
        let mut work = MwWork::default();
        let error = enumerate_points(
            &curve,
            &generator,
            &target,
            &p67_config(),
            &mut work,
            &invocation,
        )
        .unwrap_err();
        assert!(error.starts_with("resource limit exceeded"));
        assert!(work.rational_x_evaluations <= 2);
        invocation.max_elapsed = Duration::ZERO;
        assert!(invocation.check(&MwWork::default(), 0).is_err());
        assert!(parse_source(&p67_config(), &invocation).is_err());

        invocation = test_invocation();
        invocation.max_operations = 0;
        assert!(exact_rref(
            vec![vec![BigRational::one()]],
            1,
            &mut MwWork::default(),
            &invocation,
        )
        .is_err());
        invocation.completed_work = MwWork {
            source_group_ops: 1,
            ..MwWork::default()
        };
        assert!(exact_rref(
            vec![vec![BigRational::one()]],
            1,
            &mut MwWork::default(),
            &invocation,
        )
        .is_err());
        assert!(unique_modular_solution(
            &[],
            0,
            &BigInt::from(53),
            &mut MwWork::default(),
            Some(&invocation),
        )
        .is_err());
        let mut lll_basis = vec![
            vec![BigInt::from(1), BigInt::zero()],
            vec![BigInt::zero(), BigInt::one()],
        ];
        assert!(
            crate::cryptanalysis::lattice::lll_reduce_hp_with_checkpoint(
                &mut lll_basis,
                0.99,
                &mut || Err("resource limit exceeded"),
            )
            .is_err()
        );

        invocation.max_operations = 2;
        invocation.completed_work = MwWork {
            source_group_ops: 3,
            ..MwWork::default()
        };
        assert!(invocation.check(&MwWork::default(), 0).is_err());
        invocation.max_operations = 3;
        assert!(invocation.check(&MwWork::default(), 0).is_ok());

        let config = p67_config();
        let forced = analyze_mw_coordinate_target(&config, ["1".into(), "3".into()]).unwrap();
        assert!(forced.work.total_charged_ops > 0);
        assert_eq!(forced.work.total_charged_ops, forced.work.charged_ops());
    }

    #[test]
    fn forced_generator_and_negation_are_not_honest_positives() {
        let config = p67_config();
        let generator = analyze_mw_coordinate_target(&config, ["1".into(), "3".into()]).unwrap();
        let negation = analyze_mw_coordinate_target(&config, ["1".into(), "64".into()]).unwrap();
        assert_eq!(
            generator.forced_classification.as_deref(),
            Some("known-group-sum-Q=G")
        );
        assert_eq!(
            negation.forced_classification.as_deref(),
            Some("known-group-sum-Q=-G")
        );
        assert!(!generator.honest_positive);
        assert!(!negation.honest_positive);
    }
}
