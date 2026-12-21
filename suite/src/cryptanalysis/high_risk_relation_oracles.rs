//! Small, exact building blocks for high-risk relation-oracle experiments.
//!
//! This module deliberately separates three kinds of evidence:
//!
//! * rational point operations and relation certificates use checked `i128`
//!   arithmetic and are exact whenever they return successfully;
//! * height-pairing and elliptic-log values are caller-supplied `f64` data,
//!   useful only for proposing lattice candidates (this module implements no
//!   canonical-height or elliptic-logarithm algorithm);
//! * ML helpers are deterministic data preparation and accounting functions,
//!   not a learning algorithm or evidence of recovery.
//!
//! Overflow, degenerate lattices, and malformed inputs are errors rather than
//! silently rounded exact results.  The intended scope is small public or toy
//! instances.  All experimental conclusions drawn from this module remain
//! `[pcc:unverified]` until independently certified under the repository's
//! evidence rules.

use num_bigint::BigInt;
use num_rational::Ratio;
use num_traits::{One, Signed, ToPrimitive, Zero};
use rand::{RngCore, SeedableRng};
use rand_chacha::ChaCha20Rng;
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::error::Error;
use std::fmt;

/// Errors produced by exact arithmetic, lattice reduction, and data checks.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum OracleError {
    DivisionByZero,
    ArithmeticOverflow,
    SingularCurve,
    PointNotOnCurve,
    DimensionMismatch,
    InvalidInput(&'static str),
    DependentLattice,
    IterationLimit,
}

impl fmt::Display for OracleError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DivisionByZero => write!(f, "division by zero"),
            Self::ArithmeticOverflow => write!(f, "checked exact arithmetic overflowed"),
            Self::SingularCurve => write!(f, "the short Weierstrass curve is singular"),
            Self::PointNotOnCurve => write!(f, "point is not on the specified curve"),
            Self::DimensionMismatch => write!(f, "input dimensions do not agree"),
            Self::InvalidInput(message) => write!(f, "invalid input: {message}"),
            Self::DependentLattice => write!(f, "lattice rows are linearly dependent"),
            Self::IterationLimit => write!(f, "exact LLL reached its iteration limit"),
        }
    }
}

impl Error for OracleError {}

/// A canonical rational number backed by checked `i128` limbs.
///
/// The denominator is always positive and nonzero, and numerator and
/// denominator are coprime.  This is intentionally a small exact type, not an
/// arbitrary-precision replacement.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Rational {
    numerator: i128,
    denominator: i128,
}

impl Rational {
    pub const fn zero() -> Self {
        Self {
            numerator: 0,
            denominator: 1,
        }
    }

    pub const fn one() -> Self {
        Self {
            numerator: 1,
            denominator: 1,
        }
    }

    pub const fn from_integer(numerator: i128) -> Self {
        Self {
            numerator,
            denominator: 1,
        }
    }

    pub const fn from_i64(numerator: i64) -> Self {
        Self::from_integer(numerator as i128)
    }

    pub fn new(numerator: i128, denominator: i128) -> Result<Self, OracleError> {
        if denominator == 0 {
            return Err(OracleError::DivisionByZero);
        }
        if numerator == 0 {
            return Ok(Self::zero());
        }
        let negative = (numerator < 0) != (denominator < 0);
        let mut n = numerator.unsigned_abs();
        let mut d = denominator.unsigned_abs();
        let divisor = gcd_u128(n, d);
        n /= divisor;
        d /= divisor;
        if d > i128::MAX as u128 {
            return Err(OracleError::ArithmeticOverflow);
        }
        let signed_numerator = if negative {
            if n == (i128::MAX as u128) + 1 {
                i128::MIN
            } else if n <= i128::MAX as u128 {
                -(n as i128)
            } else {
                return Err(OracleError::ArithmeticOverflow);
            }
        } else {
            i128::try_from(n).map_err(|_| OracleError::ArithmeticOverflow)?
        };
        Ok(Self {
            numerator: signed_numerator,
            denominator: d as i128,
        })
    }

    pub const fn numerator(self) -> i128 {
        self.numerator
    }

    pub const fn denominator(self) -> i128 {
        self.denominator
    }

    pub const fn is_zero(self) -> bool {
        self.numerator == 0
    }

    pub const fn is_integer(self) -> bool {
        self.denominator == 1
    }

    pub fn checked_neg(self) -> Result<Self, OracleError> {
        Ok(Self {
            numerator: self
                .numerator
                .checked_neg()
                .ok_or(OracleError::ArithmeticOverflow)?,
            denominator: self.denominator,
        })
    }

    pub fn checked_add(self, rhs: Self) -> Result<Self, OracleError> {
        let left = self
            .numerator
            .checked_mul(rhs.denominator)
            .ok_or(OracleError::ArithmeticOverflow)?;
        let right = rhs
            .numerator
            .checked_mul(self.denominator)
            .ok_or(OracleError::ArithmeticOverflow)?;
        let numerator = left
            .checked_add(right)
            .ok_or(OracleError::ArithmeticOverflow)?;
        let denominator = self
            .denominator
            .checked_mul(rhs.denominator)
            .ok_or(OracleError::ArithmeticOverflow)?;
        Self::new(numerator, denominator)
    }

    pub fn checked_sub(self, rhs: Self) -> Result<Self, OracleError> {
        self.checked_add(rhs.checked_neg()?)
    }

    pub fn checked_mul(self, rhs: Self) -> Result<Self, OracleError> {
        // Cross-cancellation both reduces work and admits products whose
        // unreduced intermediate numerator would not fit in i128.
        let left_divisor = gcd_u128(
            self.numerator.unsigned_abs(),
            rhs.denominator.unsigned_abs(),
        );
        let right_divisor = gcd_u128(
            rhs.numerator.unsigned_abs(),
            self.denominator.unsigned_abs(),
        );
        let left_n = reduce_signed(self.numerator, left_divisor)?;
        let left_d = self.denominator / right_divisor as i128;
        let right_n = reduce_signed(rhs.numerator, right_divisor)?;
        let right_d = rhs.denominator / left_divisor as i128;
        let numerator = left_n
            .checked_mul(right_n)
            .ok_or(OracleError::ArithmeticOverflow)?;
        let denominator = left_d
            .checked_mul(right_d)
            .ok_or(OracleError::ArithmeticOverflow)?;
        Self::new(numerator, denominator)
    }

    pub fn checked_div(self, rhs: Self) -> Result<Self, OracleError> {
        if rhs.is_zero() {
            return Err(OracleError::DivisionByZero);
        }
        self.checked_mul(Self::new(rhs.denominator, rhs.numerator)?)
    }

    pub fn checked_square(self) -> Result<Self, OracleError> {
        self.checked_mul(self)
    }

    fn round_nearest(self) -> Result<i64, OracleError> {
        // Nearest integer, with exact halves rounded away from zero.
        let quotient = self.numerator / self.denominator;
        let remainder = self.numerator % self.denominator;
        let magnitude = remainder.unsigned_abs();
        let denominator = self.denominator.unsigned_abs();
        let increment = magnitude >= denominator - magnitude;
        let rounded = if increment {
            if self.numerator < 0 {
                quotient.checked_sub(1)
            } else {
                quotient.checked_add(1)
            }
            .ok_or(OracleError::ArithmeticOverflow)?
        } else {
            quotient
        };
        i64::try_from(rounded).map_err(|_| OracleError::ArithmeticOverflow)
    }
}

impl fmt::Display for Rational {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.denominator == 1 {
            write!(f, "{}", self.numerator)
        } else {
            write!(f, "{}/{}", self.numerator, self.denominator)
        }
    }
}

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let remainder = a % b;
        a = b;
        b = remainder;
    }
    a.max(1)
}

fn reduce_signed(value: i128, divisor: u128) -> Result<i128, OracleError> {
    if divisor == 1 {
        return Ok(value);
    }
    if divisor == (i128::MAX as u128) + 1 && value == i128::MIN {
        return Ok(-1);
    }
    let divisor = i128::try_from(divisor).map_err(|_| OracleError::ArithmeticOverflow)?;
    value
        .checked_div(divisor)
        .ok_or(OracleError::ArithmeticOverflow)
}

/// `y² = x³ + ax + b` over the rational numbers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RationalCurve {
    pub a: Rational,
    pub b: Rational,
}

impl RationalCurve {
    pub fn new(a: Rational, b: Rational) -> Result<Self, OracleError> {
        let curve = Self { a, b };
        let four_a_cubed = a
            .checked_square()?
            .checked_mul(a)?
            .checked_mul(Rational::from_integer(4))?;
        let twenty_seven_b_squared = b
            .checked_square()?
            .checked_mul(Rational::from_integer(27))?;
        if four_a_cubed.checked_add(twenty_seven_b_squared)?.is_zero() {
            return Err(OracleError::SingularCurve);
        }
        Ok(curve)
    }

    pub fn from_i64(a: i64, b: i64) -> Result<Self, OracleError> {
        Self::new(Rational::from_i64(a), Rational::from_i64(b))
    }

    pub fn contains(&self, point: RationalPoint) -> Result<bool, OracleError> {
        match point {
            RationalPoint::Infinity => Ok(true),
            RationalPoint::Affine { x, y } => {
                let lhs = y.checked_square()?;
                let rhs = x
                    .checked_square()?
                    .checked_mul(x)?
                    .checked_add(self.a.checked_mul(x)?)?
                    .checked_add(self.b)?;
                Ok(lhs == rhs)
            }
        }
    }

    pub fn validate_point(&self, point: RationalPoint) -> Result<(), OracleError> {
        if self.contains(point)? {
            Ok(())
        } else {
            Err(OracleError::PointNotOnCurve)
        }
    }

    pub fn negate(&self, point: RationalPoint) -> Result<RationalPoint, OracleError> {
        self.validate_point(point)?;
        match point {
            RationalPoint::Infinity => Ok(RationalPoint::Infinity),
            RationalPoint::Affine { x, y } => Ok(RationalPoint::Affine {
                x,
                y: y.checked_neg()?,
            }),
        }
    }

    /// Exact affine group addition, including inverses, doubling, and infinity.
    pub fn add(
        &self,
        left: RationalPoint,
        right: RationalPoint,
    ) -> Result<RationalPoint, OracleError> {
        self.validate_point(left)?;
        self.validate_point(right)?;
        match (left, right) {
            (RationalPoint::Infinity, point) | (point, RationalPoint::Infinity) => Ok(point),
            (RationalPoint::Affine { x: x1, y: y1 }, RationalPoint::Affine { x: x2, y: y2 }) => {
                if x1 == x2 && y1.checked_add(y2)?.is_zero() {
                    return Ok(RationalPoint::Infinity);
                }
                let slope = if x1 == x2 {
                    if y1 != y2 {
                        return Err(OracleError::PointNotOnCurve);
                    }
                    let numerator = Rational::from_integer(3)
                        .checked_mul(x1.checked_square()?)?
                        .checked_add(self.a)?;
                    let denominator = Rational::from_integer(2).checked_mul(y1)?;
                    numerator.checked_div(denominator)?
                } else {
                    y2.checked_sub(y1)?.checked_div(x2.checked_sub(x1)?)?
                };
                let x3 = slope.checked_square()?.checked_sub(x1)?.checked_sub(x2)?;
                let y3 = slope.checked_mul(x1.checked_sub(x3)?)?.checked_sub(y1)?;
                let result = RationalPoint::Affine { x: x3, y: y3 };
                self.validate_point(result)?;
                Ok(result)
            }
        }
    }

    pub fn subtract(
        &self,
        left: RationalPoint,
        right: RationalPoint,
    ) -> Result<RationalPoint, OracleError> {
        self.add(left, self.negate(right)?)
    }

    /// Signed double-and-add.  `i64::MIN` is handled through `unsigned_abs`.
    pub fn scalar_mul(
        &self,
        scalar: i64,
        point: RationalPoint,
    ) -> Result<RationalPoint, OracleError> {
        self.validate_point(point)?;
        let mut remaining = scalar.unsigned_abs();
        let mut base = if scalar < 0 {
            self.negate(point)?
        } else {
            point
        };
        let mut accumulator = RationalPoint::Infinity;
        while remaining != 0 {
            if remaining & 1 == 1 {
                accumulator = self.add(accumulator, base)?;
            }
            remaining >>= 1;
            if remaining != 0 {
                base = self.add(base, base)?;
            }
        }
        Ok(accumulator)
    }

    pub fn linear_combination(
        &self,
        points: &[RationalPoint],
        coefficients: &[i64],
    ) -> Result<RationalPoint, OracleError> {
        if points.len() != coefficients.len() {
            return Err(OracleError::DimensionMismatch);
        }
        let mut result = RationalPoint::Infinity;
        for (&point, &coefficient) in points.iter().zip(coefficients) {
            let term = self.scalar_mul(coefficient, point)?;
            result = self.add(result, term)?;
        }
        Ok(result)
    }
}

/// A point on a rational short Weierstrass curve.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum RationalPoint {
    Infinity,
    Affine { x: Rational, y: Rational },
}

impl RationalPoint {
    pub const fn infinity() -> Self {
        Self::Infinity
    }

    pub const fn affine(x: Rational, y: Rational) -> Self {
        Self::Affine { x, y }
    }

    pub fn from_i64(x: i64, y: i64) -> Self {
        Self::affine(Rational::from_i64(x), Rational::from_i64(y))
    }
}

/// Exact metrics and coefficients for a certified kernel relation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExactRelationCertificate {
    pub coefficients: Vec<i64>,
    pub support: usize,
    pub l1_norm: u128,
    pub squared_l2_norm: u128,
}

fn coefficient_metrics(coefficients: &[i64]) -> Result<(usize, u128, u128), OracleError> {
    let mut support = 0usize;
    let mut l1 = 0u128;
    let mut l2 = 0u128;
    for &coefficient in coefficients {
        let magnitude = u128::from(coefficient.unsigned_abs());
        if magnitude != 0 {
            support += 1;
        }
        l1 = l1
            .checked_add(magnitude)
            .ok_or(OracleError::ArithmeticOverflow)?;
        l2 = l2
            .checked_add(
                magnitude
                    .checked_mul(magnitude)
                    .ok_or(OracleError::ArithmeticOverflow)?,
            )
            .ok_or(OracleError::ArithmeticOverflow)?;
    }
    Ok((support, l1, l2))
}

/// Certify `Σ coefficients[i] · points[i] = O` using exact group operations.
pub fn certify_relation(
    curve: &RationalCurve,
    points: &[RationalPoint],
    coefficients: &[i64],
) -> Result<ExactRelationCertificate, OracleError> {
    if curve.linear_combination(points, coefficients)? != RationalPoint::Infinity {
        return Err(OracleError::InvalidInput(
            "coefficients do not form a kernel relation",
        ));
    }
    let (support, l1_norm, squared_l2_norm) = coefficient_metrics(coefficients)?;
    Ok(ExactRelationCertificate {
        coefficients: coefficients.to_vec(),
        support,
        l1_norm,
        squared_l2_norm,
    })
}

/// Certify an arbitrary-target decomposition `Σ c_i P_i = target`.
///
/// A small height-pairing residual, a predicate match, or an ML score is never
/// accepted as a substitute for this exact equality.
pub fn certify_target_decomposition(
    curve: &RationalCurve,
    points: &[RationalPoint],
    coefficients: &[i64],
    target: RationalPoint,
) -> Result<ExactRelationCertificate, OracleError> {
    curve.validate_point(target)?;
    if curve.linear_combination(points, coefficients)? != target {
        return Err(OracleError::InvalidInput(
            "coefficients do not decompose the target",
        ));
    }
    let (support, l1_norm, squared_l2_norm) = coefficient_metrics(coefficients)?;
    Ok(ExactRelationCertificate {
        coefficients: coefficients.to_vec(),
        support,
        l1_norm,
        squared_l2_norm,
    })
}

/// Result of the simple affine integrality predicate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct IntegralPredicateResult {
    pub is_affine: bool,
    pub integral_x: bool,
    pub integral_y: bool,
    pub passed: bool,
}

/// Evaluate whether a point is affine and has integral `x` and `y` coordinates.
pub fn evaluate_integral_predicate(
    curve: &RationalCurve,
    point: RationalPoint,
) -> Result<IntegralPredicateResult, OracleError> {
    curve.validate_point(point)?;
    match point {
        RationalPoint::Infinity => Ok(IntegralPredicateResult {
            is_affine: false,
            integral_x: false,
            integral_y: false,
            passed: false,
        }),
        RationalPoint::Affine { x, y } => Ok(IntegralPredicateResult {
            is_affine: true,
            integral_x: x.is_integer(),
            integral_y: y.is_integer(),
            passed: x.is_integer() && y.is_integer(),
        }),
    }
}

/// Result of checking the exact differential `after - before = expected_delta`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DifferentialPredicateResult {
    pub actual_delta: RationalPoint,
    pub expected_delta: RationalPoint,
    pub passed: bool,
}

pub fn evaluate_differential_predicate(
    curve: &RationalCurve,
    before: RationalPoint,
    after: RationalPoint,
    expected_delta: RationalPoint,
) -> Result<DifferentialPredicateResult, OracleError> {
    curve.validate_point(expected_delta)?;
    let actual_delta = curve.subtract(after, before)?;
    Ok(DifferentialPredicateResult {
        actual_delta,
        expected_delta,
        passed: actual_delta == expected_delta,
    })
}

/// Exact LLL output, including the row transform from the input basis.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExactLllOutput {
    pub reduced_basis: Vec<Vec<i64>>,
    pub transform: Vec<Vec<i64>>,
    pub delta: Rational,
    pub iterations: usize,
}

impl ExactLllOutput {
    /// Check both `reduced_basis = transform · input_basis` and the exact LLL
    /// size/Lovász conditions.  No floating-point Gram–Schmidt is involved.
    pub fn certify(&self, input_basis: &[Vec<i64>]) -> Result<bool, OracleError> {
        if self.reduced_basis.len() != input_basis.len()
            || self.transform.len() != input_basis.len()
            || self
                .transform
                .iter()
                .any(|row| row.len() != input_basis.len())
        {
            return Err(OracleError::DimensionMismatch);
        }
        let dimension = input_basis.first().map_or(0, Vec::len);
        if input_basis.iter().any(|row| row.len() != dimension)
            || self.reduced_basis.iter().any(|row| row.len() != dimension)
        {
            return Err(OracleError::DimensionMismatch);
        }
        for (output_row, transform_row) in self.reduced_basis.iter().zip(&self.transform) {
            for coordinate in 0..dimension {
                let mut value = 0i128;
                for (coefficient, input_row) in transform_row.iter().zip(input_basis) {
                    let term = i128::from(*coefficient)
                        .checked_mul(i128::from(input_row[coordinate]))
                        .ok_or(OracleError::ArithmeticOverflow)?;
                    value = value
                        .checked_add(term)
                        .ok_or(OracleError::ArithmeticOverflow)?;
                }
                if value != i128::from(output_row[coordinate]) {
                    return Ok(false);
                }
            }
        }
        exact_lll_reduced(&self.reduced_basis, self.delta)
    }
}

/// Exact, deliberately small LLL with `delta = 3/4`.
///
/// Every Gram–Schmidt coefficient is rational.  The implementation favors
/// auditability over speed and is intended for the tiny relation lattices in
/// this module, not cryptographic-size lattice reduction.
pub fn exact_lll_reduce(
    input_basis: &[Vec<i64>],
    max_iterations: usize,
) -> Result<ExactLllOutput, OracleError> {
    exact_lll_reduce_with_delta(input_basis, Rational::new(3, 4)?, max_iterations)
}

/// Exact LLL with a rational `delta` strictly between `1/4` and `1`.
pub fn exact_lll_reduce_with_delta(
    input_basis: &[Vec<i64>],
    delta: Rational,
    max_iterations: usize,
) -> Result<ExactLllOutput, OracleError> {
    if max_iterations == 0 {
        return Err(OracleError::InvalidInput(
            "LLL iteration limit must be positive",
        ));
    }
    if rational_compare(delta, Rational::new(1, 4)?)? != std::cmp::Ordering::Greater
        || rational_compare(delta, Rational::one())? != std::cmp::Ordering::Less
    {
        return Err(OracleError::InvalidInput("LLL delta must be in (1/4, 1)"));
    }
    let rows = input_basis.len();
    if rows == 0 {
        return Ok(ExactLllOutput {
            reduced_basis: Vec::new(),
            transform: Vec::new(),
            delta,
            iterations: 0,
        });
    }
    let dimension = input_basis[0].len();
    if dimension == 0 || input_basis.iter().any(|row| row.len() != dimension) {
        return Err(OracleError::DimensionMismatch);
    }
    let mut basis = input_basis.to_vec();
    let mut transform = identity_matrix(rows);
    // Reject dependent inputs before entering the reduction loop.
    gram_schmidt_exact(&basis)?;
    let mut k = 1usize;
    let mut iterations = 0usize;
    while k < rows {
        iterations += 1;
        if iterations > max_iterations {
            return Err(OracleError::IterationLimit);
        }
        for j in (0..k).rev() {
            let gs = gram_schmidt_exact(&basis)?;
            if gs.mu[k][j].numerator.unsigned_abs() > (gs.mu[k][j].denominator.unsigned_abs() / 2) {
                let quotient = gs.mu[k][j].round_nearest()?;
                if quotient != 0 {
                    let source = basis[j].clone();
                    subtract_row_multiple(&mut basis[k], &source, quotient)?;
                    let source = transform[j].clone();
                    subtract_row_multiple(&mut transform[k], &source, quotient)?;
                }
            }
        }
        let gs = gram_schmidt_exact(&basis)?;
        let threshold = delta
            .checked_sub(gs.mu[k][k - 1].checked_square()?)?
            .checked_mul(gs.norms[k - 1])?;
        if rational_compare(gs.norms[k], threshold)? != std::cmp::Ordering::Less {
            k += 1;
        } else {
            basis.swap(k, k - 1);
            transform.swap(k, k - 1);
            k = k.saturating_sub(1).max(1);
        }
    }
    let output = ExactLllOutput {
        reduced_basis: basis,
        transform,
        delta,
        iterations,
    };
    if !output.certify(input_basis)? {
        return Err(OracleError::InvalidInput(
            "internal exact LLL certification failed",
        ));
    }
    Ok(output)
}

fn identity_matrix(size: usize) -> Vec<Vec<i64>> {
    (0..size)
        .map(|row| {
            (0..size)
                .map(|column| if row == column { 1 } else { 0 })
                .collect()
        })
        .collect()
}

fn subtract_row_multiple(
    target: &mut [i64],
    source: &[i64],
    multiple: i64,
) -> Result<(), OracleError> {
    if target.len() != source.len() {
        return Err(OracleError::DimensionMismatch);
    }
    for (target_entry, &source_entry) in target.iter_mut().zip(source) {
        let value = i128::from(*target_entry)
            .checked_sub(
                i128::from(multiple)
                    .checked_mul(i128::from(source_entry))
                    .ok_or(OracleError::ArithmeticOverflow)?,
            )
            .ok_or(OracleError::ArithmeticOverflow)?;
        *target_entry = i64::try_from(value).map_err(|_| OracleError::ArithmeticOverflow)?;
    }
    Ok(())
}

struct ExactGramSchmidt {
    mu: Vec<Vec<Rational>>,
    norms: Vec<Rational>,
}

fn gram_schmidt_exact(basis: &[Vec<i64>]) -> Result<ExactGramSchmidt, OracleError> {
    let rows = basis.len();
    let dimension = basis.first().map_or(0, Vec::len);
    let mut stars = vec![vec![Rational::zero(); dimension]; rows];
    let mut mu = vec![vec![Rational::zero(); rows]; rows];
    let mut norms = vec![Rational::zero(); rows];
    for i in 0..rows {
        for (star, &entry) in stars[i].iter_mut().zip(&basis[i]) {
            *star = Rational::from_i64(entry);
        }
        for j in 0..i {
            let mut dot = Rational::zero();
            for (&entry, &orthogonal) in basis[i].iter().zip(&stars[j]) {
                dot = dot.checked_add(Rational::from_i64(entry).checked_mul(orthogonal)?)?;
            }
            mu[i][j] = dot.checked_div(norms[j])?;
            let orthogonal_row = stars[j].clone();
            for (star, orthogonal) in stars[i].iter_mut().zip(orthogonal_row) {
                *star = star.checked_sub(mu[i][j].checked_mul(orthogonal)?)?;
            }
        }
        for &orthogonal in &stars[i] {
            norms[i] = norms[i].checked_add(orthogonal.checked_square()?)?;
        }
        if norms[i].is_zero() {
            return Err(OracleError::DependentLattice);
        }
    }
    Ok(ExactGramSchmidt { mu, norms })
}

fn exact_lll_reduced(basis: &[Vec<i64>], delta: Rational) -> Result<bool, OracleError> {
    if basis.len() < 2 {
        if basis.is_empty() {
            return Ok(true);
        }
        gram_schmidt_exact(basis)?;
        return Ok(true);
    }
    let gs = gram_schmidt_exact(basis)?;
    for (i, row) in gs.mu.iter().enumerate() {
        for coefficient in row.iter().take(i) {
            if coefficient.numerator.unsigned_abs() > coefficient.denominator.unsigned_abs() / 2 {
                return Ok(false);
            }
        }
    }
    for k in 1..basis.len() {
        let threshold = delta
            .checked_sub(gs.mu[k][k - 1].checked_square()?)?
            .checked_mul(gs.norms[k - 1])?;
        if rational_compare(gs.norms[k], threshold)? == std::cmp::Ordering::Less {
            return Ok(false);
        }
    }
    Ok(true)
}

fn rational_compare(left: Rational, right: Rational) -> Result<std::cmp::Ordering, OracleError> {
    let lhs = left
        .numerator
        .checked_mul(right.denominator)
        .ok_or(OracleError::ArithmeticOverflow)?;
    let rhs = right
        .numerator
        .checked_mul(left.denominator)
        .ok_or(OracleError::ArithmeticOverflow)?;
    Ok(lhs.cmp(&rhs))
}

/// Caller-supplied approximate height data used solely to generate candidates.
///
/// `height_pairing[i][j]` is interpreted as the supplied approximation to
/// `<P_i, P_j>`, and `elliptic_logs[i]` as the supplied elliptic-log coordinate.
/// The constructor checks shape, finiteness, and symmetry; it does not claim to
/// compute canonical heights, prove positive-definiteness, or validate the
/// numerical provenance of either input.
#[derive(Clone, Debug, PartialEq)]
pub struct HeightPairingData {
    pub elliptic_logs: Vec<f64>,
    pub height_pairing: Vec<Vec<f64>>,
    pub precision_bits: u32,
}

impl HeightPairingData {
    pub fn new(
        elliptic_logs: Vec<f64>,
        height_pairing: Vec<Vec<f64>>,
        precision_bits: u32,
    ) -> Result<Self, OracleError> {
        let dimension = elliptic_logs.len();
        if dimension == 0 || precision_bits == 0 {
            return Err(OracleError::InvalidInput(
                "height data and precision must be nonempty",
            ));
        }
        if elliptic_logs.iter().any(|value| !value.is_finite())
            || height_pairing.len() != dimension
            || height_pairing
                .iter()
                .any(|row| row.len() != dimension || row.iter().any(|value| !value.is_finite()))
        {
            return Err(OracleError::DimensionMismatch);
        }
        for (i, row) in height_pairing.iter().enumerate() {
            if row[i] < 0.0 {
                return Err(OracleError::InvalidInput(
                    "negative diagonal height pairing",
                ));
            }
            for (j, &value) in row.iter().take(i).enumerate() {
                if value != height_pairing[j][i] {
                    return Err(OracleError::InvalidInput(
                        "height pairing must be symmetric",
                    ));
                }
            }
        }
        Ok(Self {
            elliptic_logs,
            height_pairing,
            precision_bits,
        })
    }

    /// Approximate quadratic score for ranking candidates only.
    pub fn approximate_norm_squared(&self, coefficients: &[i64]) -> Result<f64, OracleError> {
        if coefficients.len() != self.elliptic_logs.len() {
            return Err(OracleError::DimensionMismatch);
        }
        let mut result = 0.0f64;
        for (i, &left) in coefficients.iter().enumerate() {
            for (j, &right) in coefficients.iter().enumerate() {
                result += (left as f64) * self.height_pairing[i][j] * (right as f64);
            }
        }
        if result.is_finite() {
            Ok(result)
        } else {
            Err(OracleError::InvalidInput(
                "nonfinite approximate pairing score",
            ))
        }
    }

    /// Build the usual `[I | round(scale · elliptic_log)]` proposal lattice.
    /// Rounding affects proposals only; every accepted relation is rechecked
    /// with [`certify_relation`].
    pub fn relation_lattice(&self, scale: i64) -> Result<Vec<Vec<i64>>, OracleError> {
        if scale <= 0 {
            return Err(OracleError::InvalidInput("lattice scale must be positive"));
        }
        let dimension = self.elliptic_logs.len();
        let mut basis = vec![vec![0i64; dimension + 1]; dimension];
        for (i, (row, &log)) in basis.iter_mut().zip(&self.elliptic_logs).enumerate() {
            row[i] = 1;
            let scaled = (log * scale as f64).round();
            if !scaled.is_finite() || scaled < i64::MIN as f64 || scaled >= i64::MAX as f64 {
                return Err(OracleError::ArithmeticOverflow);
            }
            row[dimension] = scaled as i64;
        }
        Ok(basis)
    }
}

/// A candidate-generation run followed by independent exact relation checks.
#[derive(Clone, Debug)]
pub struct HeightPairingExperiment {
    pub data: HeightPairingData,
    pub lattice: Vec<Vec<i64>>,
    pub lll: ExactLllOutput,
    pub certified_relations: Vec<ExactRelationCertificate>,
    pub rejected_rows: usize,
}

/// Reduce a supplied height/log lattice and retain only exactly certified rows.
/// No precision ladder or numerical height computation is implied by this one
/// scale; callers must record separate scales as separate experiments.
pub fn run_height_pairing_experiment(
    curve: &RationalCurve,
    points: &[RationalPoint],
    data: HeightPairingData,
    scale: i64,
    max_iterations: usize,
) -> Result<HeightPairingExperiment, OracleError> {
    if points.len() != data.elliptic_logs.len() {
        return Err(OracleError::DimensionMismatch);
    }
    let lattice = data.relation_lattice(scale)?;
    let lll = exact_lll_reduce(&lattice, max_iterations)?;
    let dimension = points.len();
    let mut seen = BTreeSet::new();
    let mut certified_relations = Vec::new();
    let mut rejected_rows = 0usize;
    for coefficients in &lll.transform {
        let relation_coefficients = &coefficients[..dimension];
        if relation_coefficients
            .iter()
            .all(|&coefficient| coefficient == 0)
            || !seen.insert(relation_coefficients.to_vec())
        {
            rejected_rows += 1;
            continue;
        }
        match certify_relation(curve, points, relation_coefficients) {
            Ok(certificate) => certified_relations.push(certificate),
            Err(OracleError::InvalidInput(_)) => rejected_rows += 1,
            Err(error) => return Err(error),
        }
    }
    Ok(HeightPairingExperiment {
        data,
        lattice,
        lll,
        certified_relations,
        rejected_rows,
    })
}

/// Deterministic, transparent coefficient features for classical or ML models.
pub const RELATION_FEATURE_NAMES: [&str; 4] = [
    "support",
    "l1_norm",
    "squared_l2_norm",
    "max_abs_coefficient",
];

pub fn relation_features(coefficients: &[i64]) -> Result<Vec<f64>, OracleError> {
    let (support, l1, l2) = coefficient_metrics(coefficients)?;
    let maximum = coefficients
        .iter()
        .map(|coefficient| coefficient.unsigned_abs())
        .max()
        .unwrap_or(0);
    Ok(vec![support as f64, l1 as f64, l2 as f64, maximum as f64])
}

/// Typed cell-specific supervised labels (`PROTOCOL.md` §8).
///
/// Each cell uses its own verified label; `RecoveryEvidence::label` is removed
/// per v0.2 so proxy or partial checks are never conflated with recovery.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MlLabelKind {
    VerifiedUsefulRelation,
    VerifiedDecomposition,
    Recovery,
}

/// Recovery labels require all applicable exact and independent checks.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RecoveryEvidence {
    pub exact_relation: bool,
    pub exact_target: bool,
    pub independent_finite_field_relation: bool,
    pub independent_scalar: bool,
}

impl RecoveryEvidence {
    pub const fn verified_for(self, kind: MlLabelKind) -> bool {
        match kind {
            MlLabelKind::VerifiedUsefulRelation => {
                self.exact_relation && self.independent_finite_field_relation
            }
            MlLabelKind::VerifiedDecomposition => {
                self.exact_target && self.independent_finite_field_relation
            }
            MlLabelKind::Recovery => {
                self.exact_relation
                    && self.exact_target
                    && self.independent_finite_field_relation
                    && self.independent_scalar
            }
        }
    }
}

/// One supervised sample.  `class_id` identifies the disjoint experimental
/// class (for example a curve/instance family), not the binary label.
#[derive(Clone, Debug, PartialEq)]
pub struct RelationSample {
    pub class_id: u64,
    pub features: Vec<f64>,
    pub label: bool,
}

impl RelationSample {
    pub fn new(class_id: u64, features: Vec<f64>, label: bool) -> Result<Self, OracleError> {
        if features.is_empty() || features.iter().any(|feature| !feature.is_finite()) {
            return Err(OracleError::InvalidInput(
                "sample features must be nonempty and finite",
            ));
        }
        Ok(Self {
            class_id,
            features,
            label,
        })
    }
}

/// Deterministic train/test indices with no class present on both sides.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ClassDisjointSplit {
    pub train_indices: Vec<usize>,
    pub test_indices: Vec<usize>,
    pub train_classes: Vec<u64>,
    pub test_classes: Vec<u64>,
}

/// Split whole classes after ordering them by a ChaCha20 key derived from
/// `SHA-256(seed || "split")` (`PROTOCOL.md` §2; SplitMix64 removed).
/// Rounded class counts are clamped so two or more classes produce two
/// nonempty sides; sample indices within each side remain sorted.
pub fn class_disjoint_split(
    samples: &[RelationSample],
    train_numerator: usize,
    train_denominator: usize,
    seed: u64,
) -> Result<ClassDisjointSplit, OracleError> {
    if train_denominator == 0 || train_numerator == 0 || train_numerator >= train_denominator {
        return Err(OracleError::InvalidInput(
            "training fraction must be strictly between zero and one",
        ));
    }
    let mut classes: Vec<u64> = samples.iter().map(|sample| sample.class_id).collect();
    classes.sort_unstable();
    classes.dedup();
    if classes.len() < 2 {
        return Err(OracleError::InvalidInput(
            "at least two classes are required",
        ));
    }
    let seed_bytes = seed.to_le_bytes();
    classes.sort_by_key(|&class_id| {
        let mut key_rng = chacha_stream_rng(&seed_bytes, b"split", class_id);
        (key_rng.next_u64(), class_id)
    });
    let raw = (classes.len() as u128) * (train_numerator as u128) + (train_denominator as u128) / 2;
    let rounded = (raw / (train_denominator as u128)) as usize;
    let train_count = rounded.clamp(1, classes.len() - 1);
    let train_classes: BTreeSet<u64> = classes[..train_count].iter().copied().collect();
    let test_classes: BTreeSet<u64> = classes[train_count..].iter().copied().collect();
    let mut train_indices = Vec::new();
    let mut test_indices = Vec::new();
    for (index, sample) in samples.iter().enumerate() {
        if train_classes.contains(&sample.class_id) {
            train_indices.push(index);
        } else {
            test_indices.push(index);
        }
    }
    Ok(ClassDisjointSplit {
        train_indices,
        test_indices,
        train_classes: train_classes.into_iter().collect(),
        test_classes: test_classes.into_iter().collect(),
    })
}

/// Return a within-class label permutation for a shuffled-null control.
/// Per-class label counts are preserved and no sample or feature is changed.
pub fn shuffled_null_labels(
    samples: &[RelationSample],
    seed: u64,
) -> Result<Vec<bool>, OracleError> {
    if samples.is_empty() {
        return Err(OracleError::InvalidInput("null control requires samples"));
    }
    let mut by_class: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
    for (index, sample) in samples.iter().enumerate() {
        by_class.entry(sample.class_id).or_default().push(index);
    }
    let mut labels: Vec<bool> = samples.iter().map(|sample| sample.label).collect();
    let seed_bytes = seed.to_le_bytes();
    for (class_id, indices) in by_class {
        let mut rng = chacha_stream_rng(&seed_bytes, b"shuffle", class_id);
        for position in (1..indices.len()).rev() {
            let other = uniform_below_chacha(&mut rng, (position + 1) as u64) as usize;
            labels.swap(indices[position], indices[other]);
        }
    }
    Ok(labels)
}

/// Clone samples with deterministic within-class shuffled labels.
pub fn shuffled_null_control(
    samples: &[RelationSample],
    seed: u64,
) -> Result<Vec<RelationSample>, OracleError> {
    let labels = shuffled_null_labels(samples, seed)?;
    Ok(samples
        .iter()
        .cloned()
        .zip(labels)
        .map(|(mut sample, label)| {
            sample.label = label;
            sample
        })
        .collect())
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct BinaryConfusion {
    pub true_positive: u64,
    pub true_negative: u64,
    pub false_positive: u64,
    pub false_negative: u64,
}

impl BinaryConfusion {
    pub fn balanced_accuracy(self) -> Option<f64> {
        let positives = self.true_positive + self.false_negative;
        let negatives = self.true_negative + self.false_positive;
        if positives == 0 || negatives == 0 {
            return None;
        }
        Some(
            0.5 * (self.true_positive as f64 / positives as f64
                + self.true_negative as f64 / negatives as f64),
        )
    }
}

pub fn binary_confusion(
    labels: &[bool],
    predictions: &[bool],
) -> Result<BinaryConfusion, OracleError> {
    if labels.len() != predictions.len() {
        return Err(OracleError::DimensionMismatch);
    }
    let mut result = BinaryConfusion::default();
    for (&label, &prediction) in labels.iter().zip(predictions) {
        match (label, prediction) {
            (true, true) => result.true_positive += 1,
            (false, false) => result.true_negative += 1,
            (false, true) => result.false_positive += 1,
            (true, false) => result.false_negative += 1,
        }
    }
    Ok(result)
}

/// Explicit operation and memory costs.  Bytes are never added to operations.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PipelineCost {
    pub setup_ops: u64,
    pub training_ops: u64,
    pub inference_ops: u64,
    pub successful_candidate_ops: u64,
    pub failed_candidate_ops: u64,
    pub linear_algebra_ops: u64,
    pub descent_ops: u64,
    pub memory_bytes: u64,
}

impl PipelineCost {
    pub fn total_ops(self) -> u128 {
        [
            self.setup_ops,
            self.training_ops,
            self.inference_ops,
            self.successful_candidate_ops,
            self.failed_candidate_ops,
            self.linear_algebra_ops,
            self.descent_ops,
        ]
        .into_iter()
        .map(u128::from)
        .sum()
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CostLift {
    pub baseline_ops: u128,
    pub candidate_ops: u128,
    pub baseline_over_candidate: Option<f64>,
    pub candidate_over_baseline: Option<f64>,
    pub baseline_memory_bytes: u64,
    pub candidate_memory_bytes: u64,
}

pub fn cost_lift(baseline: PipelineCost, candidate: PipelineCost) -> CostLift {
    let baseline_ops = baseline.total_ops();
    let candidate_ops = candidate.total_ops();
    CostLift {
        baseline_ops,
        candidate_ops,
        baseline_over_candidate: (candidate_ops != 0)
            .then(|| baseline_ops as f64 / candidate_ops as f64),
        candidate_over_baseline: (baseline_ops != 0)
            .then(|| candidate_ops as f64 / baseline_ops as f64),
        baseline_memory_bytes: baseline.memory_bytes,
        candidate_memory_bytes: candidate.memory_bytes,
    }
}

/// Legacy multiplicative selector lift calculator (`PROTOCOL.md` §8).
///
/// Renamed `legacy_lift_unused` and excluded from gating; use [`MlFullCostModel`]
/// for v0.2 cost-derived gating.
pub fn legacy_lift_unused(
    baseline_candidates: u64,
    selected_candidates: u64,
    per_candidate_ops: u64,
    selector_overhead_ops: u128,
) -> Result<Option<f64>, OracleError> {
    if baseline_candidates == 0 || selected_candidates == 0 || per_candidate_ops == 0 {
        return Err(OracleError::InvalidInput(
            "candidate counts and per-candidate cost must be positive",
        ));
    }
    let per_candidate_ops = u128::from(per_candidate_ops);
    let overhead_candidates = selector_overhead_ops
        .checked_add(per_candidate_ops - 1)
        .ok_or(OracleError::ArithmeticOverflow)?
        / per_candidate_ops;
    if overhead_candidates >= u128::from(selected_candidates) {
        return Ok(None);
    }
    let effective = u128::from(selected_candidates) - overhead_candidates;
    Ok(Some(baseline_candidates as f64 / effective as f64))
}

fn chacha_stream_rng(seed: &[u8], label: &[u8], salt: u64) -> ChaCha20Rng {
    let key: [u8; 32] = Sha256::new()
        .chain_update(seed)
        .chain_update(label)
        .chain_update(salt.to_le_bytes())
        .finalize()
        .into();
    ChaCha20Rng::from_seed(key)
}

fn uniform_below_chacha(rng: &mut ChaCha20Rng, bound: u64) -> u64 {
    debug_assert!(bound > 0);
    let threshold = bound.wrapping_neg() % bound;
    loop {
        let value = rng.next_u64();
        if value >= threshold {
            return value % bound;
        }
    }
}

// ===========================================================================
// Stage 1: Arbitrary-precision fixed-point AGM real period & elliptic logs,
// exact BigInt/BigRational Q-curve certification mod torsion, and dual-backend
// finite-field verification (`PROTOCOL.md` §3, §4, §5).
// ===========================================================================

/// Arbitrary-precision dyadic fixed-point value `mantissa / 2^bits`.
///
/// Carries its explicit precision width (`bits`) so no silent `f64` fallback
/// occurs and callers can verify `rung_bits <= effective_bits`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigFixed {
    pub bits: u32,
    pub mantissa: BigInt,
}

impl BigFixed {
    pub fn zero(bits: u32) -> Self {
        Self {
            bits,
            mantissa: BigInt::zero(),
        }
    }

    pub fn from_i64(value: i64, bits: u32) -> Self {
        Self {
            bits,
            mantissa: BigInt::from(value) << bits as usize,
        }
    }

    pub fn from_ratio(value: &Ratio<BigInt>, bits: u32) -> Self {
        let shifted = value.numer() << bits as usize;
        let mantissa = shifted / value.denom();
        Self { bits, mantissa }
    }

    pub fn add(&self, rhs: &Self) -> Self {
        debug_assert_eq!(self.bits, rhs.bits);
        Self {
            bits: self.bits,
            mantissa: &self.mantissa + &rhs.mantissa,
        }
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        debug_assert_eq!(self.bits, rhs.bits);
        Self {
            bits: self.bits,
            mantissa: &self.mantissa - &rhs.mantissa,
        }
    }

    pub fn neg(&self) -> Self {
        Self {
            bits: self.bits,
            mantissa: -&self.mantissa,
        }
    }

    pub fn abs(&self) -> Self {
        Self {
            bits: self.bits,
            mantissa: self.mantissa.abs(),
        }
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        debug_assert_eq!(self.bits, rhs.bits);
        Self {
            bits: self.bits,
            mantissa: (&self.mantissa * &rhs.mantissa) >> self.bits as usize,
        }
    }

    pub fn div(&self, rhs: &Self) -> Result<Self, OracleError> {
        debug_assert_eq!(self.bits, rhs.bits);
        if rhs.mantissa.is_zero() {
            return Err(OracleError::DivisionByZero);
        }
        let num = &self.mantissa << self.bits as usize;
        Ok(Self {
            bits: self.bits,
            mantissa: num / &rhs.mantissa,
        })
    }

    pub fn div_i64(&self, rhs: i64) -> Result<Self, OracleError> {
        if rhs == 0 {
            return Err(OracleError::DivisionByZero);
        }
        Ok(Self {
            bits: self.bits,
            mantissa: &self.mantissa / BigInt::from(rhs),
        })
    }

    pub fn shr(&self, shift: usize) -> Self {
        Self {
            bits: self.bits,
            mantissa: &self.mantissa >> shift,
        }
    }

    pub fn sqrt(&self) -> Result<Self, OracleError> {
        if self.mantissa.is_negative() {
            return Err(OracleError::InvalidInput("sqrt of negative BigFixed"));
        }
        let shifted = &self.mantissa << self.bits as usize;
        Ok(Self {
            bits: self.bits,
            mantissa: shifted.sqrt(),
        })
    }

    /// Round `self * 2^target_bits` to the nearest integer.
    pub fn round_scaled(&self, target_bits: u32) -> BigInt {
        if target_bits == self.bits {
            return self.mantissa.clone();
        }
        if target_bits > self.bits {
            return &self.mantissa << (target_bits - self.bits) as usize;
        }
        let shift = (self.bits - target_bits) as usize;
        let half = BigInt::one() << (shift - 1);
        if self.mantissa.is_negative() {
            -((-&self.mantissa + &half) >> shift)
        } else {
            (&self.mantissa + &half) >> shift
        }
    }

    /// Compute `pi` to `bits` fractional bits via Machin's formula:
    /// `pi = 16 * atan(1/5) - 4 * atan(1/239)`.
    pub fn pi(bits: u32) -> Self {
        let guard = bits + 32;
        let a = Self::atan_inv_small(5, guard);
        let b = Self::atan_inv_small(239, guard);
        let pi_guard = (&a.mantissa * BigInt::from(16)) - (&b.mantissa * BigInt::from(4));
        Self {
            bits,
            mantissa: pi_guard >> 32,
        }
    }

    fn atan_inv_small(q: i64, bits: u32) -> Self {
        let q_bi = BigInt::from(q);
        let q2 = BigInt::from(q * q);
        let mut term = (BigInt::one() << bits as usize) / &q_bi;
        let mut sum = term.clone();
        let mut k = 1u64;
        while !term.is_zero() {
            term /= &q2;
            let denom = BigInt::from(2 * k + 1);
            let contrib = &term / &denom;
            if contrib.is_zero() {
                break;
            }
            if k % 2 == 1 {
                sum -= contrib;
            } else {
                sum += contrib;
            }
            k += 1;
        }
        Self {
            bits,
            mantissa: sum,
        }
    }

    /// Compute `atan(x)` for `|x| <= 1` using half-angle argument reduction
    /// `atan(x) = 2 * atan(x / (1 + sqrt(1 + x^2)))` followed by Taylor series.
    pub fn atan_unit(&self) -> Result<Self, OracleError> {
        let one = Self::from_i64(1, self.bits);
        let mut x = self.clone();
        let reductions = 10usize;
        for _ in 0..reductions {
            let sq = x.mul(&x);
            let denom = one.add(&one.add(&sq).sqrt()?);
            x = x.div(&denom)?;
        }
        let x2 = x.mul(&x);
        let mut power = x.clone();
        let mut sum = x.mantissa.clone();
        let mut k = 1u64;
        while !power.mantissa.is_zero() {
            power = power.mul(&x2);
            let contrib = &power.mantissa / BigInt::from(2 * k + 1);
            if contrib.is_zero() {
                break;
            }
            if k % 2 == 1 {
                sum -= contrib;
            } else {
                sum += contrib;
            }
            k += 1;
        }
        Ok(Self {
            bits: self.bits,
            mantissa: sum << reductions,
        })
    }

    /// Arithmetic-geometric mean `AGM(a, b)` for `a >= b > 0`.
    pub fn agm(a0: &Self, b0: &Self) -> Result<Self, OracleError> {
        if a0.mantissa <= BigInt::zero() || b0.mantissa <= BigInt::zero() {
            return Err(OracleError::InvalidInput("AGM requires positive inputs"));
        }
        let mut a = a0.clone();
        let mut b = b0.clone();
        let tol = BigInt::one() << 4;
        for _ in 0..1024 {
            if (&a.mantissa - &b.mantissa).abs() <= tol {
                return Ok(a);
            }
            let next_a = a.add(&b).shr(1);
            let next_b = a.mul(&b).sqrt()?;
            a = next_a;
            b = next_b;
        }
        Err(OracleError::IterationLimit)
    }
}

/// Exact `BigInt`/`BigRational` short Weierstrass curve `Y^2 = X^3 + A X + B`
/// with coordinate bit-cap enforcement `H_cert` and AGM real elliptic logs.
#[derive(Clone, Debug)]
pub struct BigShortWeierstrass {
    pub a: BigInt,
    pub b: BigInt,
    pub h_cert_bits: u32,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum BigQPoint {
    Infinity,
    Affine(Ratio<BigInt>, Ratio<BigInt>),
}

impl BigShortWeierstrass {
    pub fn new(a: i64, b: i64, h_cert_bits: u32) -> Result<Self, OracleError> {
        let a_bi = BigInt::from(a);
        let b_bi = BigInt::from(b);
        let disc = BigInt::from(4) * &a_bi * &a_bi * &a_bi + BigInt::from(27) * &b_bi * &b_bi;
        if disc.is_zero() {
            return Err(OracleError::SingularCurve);
        }
        Ok(Self {
            a: a_bi,
            b: b_bi,
            h_cert_bits,
        })
    }

    fn check_bit_cap(&self, point: &BigQPoint) -> Result<(), OracleError> {
        if let BigQPoint::Affine(x, y) = point {
            let max_bits = [
                x.numer().bits(),
                x.denom().bits(),
                y.numer().bits(),
                y.denom().bits(),
            ]
            .into_iter()
            .max()
            .unwrap_or(0);
            if max_bits > u64::from(self.h_cert_bits) {
                return Err(OracleError::ArithmeticOverflow);
            }
        }
        Ok(())
    }

    pub fn contains(&self, point: &BigQPoint) -> bool {
        match point {
            BigQPoint::Infinity => true,
            BigQPoint::Affine(x, y) => {
                let a = Ratio::from_integer(self.a.clone());
                let b = Ratio::from_integer(self.b.clone());
                y * y == x * x * x + a * x + b
            }
        }
    }

    pub fn negate(&self, point: &BigQPoint) -> BigQPoint {
        match point {
            BigQPoint::Infinity => BigQPoint::Infinity,
            BigQPoint::Affine(x, y) => BigQPoint::Affine(x.clone(), -y),
        }
    }

    pub fn add(&self, p: &BigQPoint, q: &BigQPoint) -> Result<BigQPoint, OracleError> {
        match (p, q) {
            (BigQPoint::Infinity, r) | (r, BigQPoint::Infinity) => Ok(r.clone()),
            (BigQPoint::Affine(x1, y1), BigQPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || y1.is_zero() {
                        return Ok(BigQPoint::Infinity);
                    }
                    let num = Ratio::from_integer(BigInt::from(3)) * x1 * x1
                        + Ratio::from_integer(self.a.clone());
                    let den = Ratio::from_integer(BigInt::from(2)) * y1;
                    let lam = num / den;
                    let x3 = &lam * &lam - x1 - x2;
                    let y3 = &lam * (x1 - &x3) - y1;
                    let out = BigQPoint::Affine(x3, y3);
                    self.check_bit_cap(&out)?;
                    Ok(out)
                } else {
                    let lam = (y2 - y1) / (x2 - x1);
                    let x3 = &lam * &lam - x1 - x2;
                    let y3 = &lam * (x1 - &x3) - y1;
                    let out = BigQPoint::Affine(x3, y3);
                    self.check_bit_cap(&out)?;
                    Ok(out)
                }
            }
        }
    }

    pub fn scalar_mul(&self, point: &BigQPoint, scalar: i64) -> Result<BigQPoint, OracleError> {
        let mut n = scalar.unsigned_abs();
        let mut base = if scalar < 0 {
            self.negate(point)
        } else {
            point.clone()
        };
        let mut acc = BigQPoint::Infinity;
        while n != 0 {
            if n & 1 == 1 {
                acc = self.add(&acc, &base)?;
            }
            n >>= 1;
            if n != 0 {
                base = self.add(&base, &base)?;
            }
        }
        Ok(acc)
    }

    /// `certify_relation_mod_torsion` (`PROTOCOL.md` §4): computes
    /// `T = Σ a_i P_i` exactly under `H_cert` and accepts iff `[2520]T = O`.
    ///
    /// Uses the exact Nagell–Lutz integrality theorem on integral short
    /// Weierstrass curves (`Y^2 = X^3 + A X + B`, `A, B ∈ Z`): any rational
    /// torsion point `T ≠ O` has integer coordinates `(X, Y) ∈ Z^2`, so a
    /// non-integral affine point is guaranteed non-torsion without computing
    /// `[2520]T` on huge rational denominators.
    pub fn certify_relation_mod_torsion(
        &self,
        points: &[BigQPoint],
        coefficients: &[i64],
    ) -> Result<Option<BigQPoint>, OracleError> {
        if points.len() != coefficients.len() {
            return Err(OracleError::DimensionMismatch);
        }
        let mut sum = BigQPoint::Infinity;
        for (pt, &c) in points.iter().zip(coefficients) {
            if !self.contains(pt) {
                return Err(OracleError::PointNotOnCurve);
            }
            let term = self.scalar_mul(pt, c)?;
            sum = self.add(&sum, &term)?;
        }
        match &sum {
            BigQPoint::Infinity => Ok(Some(sum)),
            BigQPoint::Affine(x, y) => {
                if !x.denom().is_one() || !y.denom().is_one() {
                    return Ok(None);
                }
                let killed = self.scalar_mul(&sum, 2520)?;
                if killed == BigQPoint::Infinity {
                    Ok(Some(sum))
                } else {
                    Ok(None)
                }
            }
        }
    }

    /// Three real roots `e1 > e2 > e3` of `X^3 + A X + B = 0` when `Δ > 0`.
    pub fn real_roots(&self, bits: u32) -> Result<[BigFixed; 3], OracleError> {
        let disc = BigInt::from(-16)
            * (BigInt::from(4) * &self.a * &self.a * &self.a
                + BigInt::from(27) * &self.b * &self.b);
        if disc <= BigInt::zero() || self.a >= BigInt::zero() {
            return Err(OracleError::InvalidInput(
                "real_roots requires Δ > 0 (three distinct real roots)",
            ));
        }
        let work = bits + 64;
        let a_fx = BigFixed {
            bits: work,
            mantissa: &self.a << work as usize,
        };
        let b_fx = BigFixed {
            bits: work,
            mantissa: &self.b << work as usize,
        };
        let neg_a_over_3 = a_fx.neg().div_i64(3)?;
        let crit = neg_a_over_3.sqrt()?;
        let bound_int = BigInt::one() + self.a.abs().max(self.b.abs());
        let bound = BigFixed {
            bits: work,
            mantissa: &bound_int << work as usize,
        };
        let eval = |x: &BigFixed| -> BigFixed {
            x.mul(x).mul(x).add(&a_fx.mul(x)).add(&b_fx)
        };
        let deriv = |x: &BigFixed| -> BigFixed {
            let three = BigFixed::from_i64(3, work);
            three.mul(&x.mul(x)).add(&a_fx)
        };
        let find_root = |lo_in: BigFixed, hi_in: BigFixed| -> Result<BigFixed, OracleError> {
            let mut lo = lo_in;
            let mut hi = hi_in;
            let f_lo_neg = eval(&lo).mantissa.is_negative();
            for _ in 0..80 {
                let mid = lo.add(&hi).shr(1);
                let fm = eval(&mid);
                if fm.mantissa.is_zero() {
                    lo = mid.clone();
                    hi = mid;
                    break;
                }
                if fm.mantissa.is_negative() == f_lo_neg {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let mut x = lo.add(&hi).shr(1);
            let tol = BigInt::one() << 4;
            for _ in 0..64 {
                let fx = eval(&x);
                if fx.mantissa.abs() <= tol {
                    break;
                }
                let dfx = deriv(&x);
                let step = fx.div(&dfx)?;
                x = x.sub(&step);
                if step.mantissa.abs() <= tol {
                    break;
                }
            }
            Ok(BigFixed {
                bits,
                mantissa: x.mantissa >> 64,
            })
        };
        let e3 = find_root(bound.neg(), crit.neg())?;
        let e2 = find_root(crit.neg(), crit.clone())?;
        let e1 = find_root(crit, bound)?;
        Ok([e1, e2, e3])
    }

    /// Real period `ω₁ = π / AGM(sqrt(e1 - e3), sqrt(e1 - e2))` to `bits` bits.
    pub fn real_period(&self, bits: u32) -> Result<(BigFixed, [BigFixed; 3]), OracleError> {
        let work = bits + 64;
        let roots = self.real_roots(work)?;
        let a0 = roots[0].sub(&roots[2]).sqrt()?;
        let b0 = roots[0].sub(&roots[1]).sqrt()?;
        let agm_val = BigFixed::agm(&a0, &b0)?;
        let pi = BigFixed::pi(work);
        let omega1 = pi.div(&agm_val)?;
        Ok((
            BigFixed {
                bits,
                mantissa: omega1.mantissa >> 64,
            },
            [
                BigFixed {
                    bits,
                    mantissa: roots[0].mantissa.clone() >> 64,
                },
                BigFixed {
                    bits,
                    mantissa: roots[1].mantissa.clone() >> 64,
                },
                BigFixed {
                    bits,
                    mantissa: roots[2].mantissa.clone() >> 64,
                },
            ],
        ))
    }

    /// Real elliptic logarithm `ψ(2P) ∈ [0, ω₁)` via AGM Landen descent
    /// (`PROTOCOL.md` §5: `2P` lies on the identity component `X > e1`).
    pub fn elliptic_log_doubled(
        &self,
        point: &BigQPoint,
        bits: u32,
    ) -> Result<(BigFixed, BigFixed), OracleError> {
        let work = bits + 64;
        let (omega_work, roots_work) = self.real_period(work)?;
        let pi_half = BigFixed::pi(work).shr(1);
        self.elliptic_log_doubled_with_period(point, bits, &omega_work, &roots_work, &pi_half)
    }

    /// Precomputed-period variant of [`Self::elliptic_log_doubled`] so
    /// `real_period` and `pi` are computed once per precision rung.
    pub fn elliptic_log_doubled_with_period(
        &self,
        point: &BigQPoint,
        bits: u32,
        omega_work: &BigFixed,
        roots_work: &[BigFixed; 3],
        pi_half: &BigFixed,
    ) -> Result<(BigFixed, BigFixed), OracleError> {
        let work = bits + 64;
        let doubled = self.add(point, point)?;
        let omega_out = BigFixed {
            bits,
            mantissa: &omega_work.mantissa >> 64,
        };
        let BigQPoint::Affine(x_rat, y_rat) = doubled else {
            return Ok((BigFixed::zero(bits), omega_out));
        };
        if y_rat.is_zero() {
            return Ok((omega_out.shr(1), omega_out));
        }
        let x_fx = BigFixed::from_ratio(&x_rat, work);
        let e1 = &roots_work[0];
        let e2 = &roots_work[1];
        let e3 = &roots_work[2];
        let x_minus_e1 = x_fx.sub(e1);
        let x_minus_e3 = x_fx.sub(e3);
        if x_minus_e1.mantissa <= BigInt::zero() || x_minus_e3.mantissa <= BigInt::zero() {
            return Err(OracleError::InvalidInput(
                "2P did not land on the identity component X > e1",
            ));
        }
        let a0 = e1.sub(e3).sqrt()?;
        let b0 = e1.sub(e2).sqrt()?;
        let denom_r = x_minus_e3.sqrt()?;
        let s0 = a0.div(&denom_r)?;
        let c0 = x_minus_e1.sqrt()?.div(&denom_r)?;
        let phi0 = if s0.mantissa <= c0.mantissa {
            s0.div(&c0)?.atan_unit()?
        } else {
            pi_half.sub(&c0.div(&s0)?.atan_unit()?)
        };

        let mut acc = phi0;
        let mut a = a0;
        let mut b = b0;
        let mut c = c0;
        let mut s = s0;
        let tol = BigInt::one() << 4;
        for step in 1..=1024usize {
            if (&a.mantissa - &b.mantissa).abs() <= tol {
                break;
            }
            let c2 = c.mul(&c);
            let s2 = s.mul(&s);
            let ac2 = a.mul(&c2);
            let bs2 = b.mul(&s2);
            let denom = ac2.add(&bs2);
            let numer = a.sub(&b).mul(&s).mul(&c);
            let eps = numer.div(&denom)?.atan_unit()?;
            acc = acc.sub(&eps.shr(step));

            let a2c2 = a.mul(&a).mul(&c2);
            let b2s2 = b.mul(&b).mul(&s2);
            let r = a2c2.add(&b2s2).sqrt()?;
            let c_next = ac2.sub(&bs2).div(&r)?;
            let s_next = a.add(&b).mul(&s).mul(&c).div(&r)?;
            let a_next = a.add(&b).shr(1);
            let b_next = a.mul(&b).sqrt()?;
            a = a_next;
            b = b_next;
            c = c_next;
            s = s_next;
        }
        let integral = acc.div(&a)?;
        let psi_work = if y_rat.is_positive() {
            integral
        } else {
            omega_work.sub(&integral)
        };
        Ok((
            BigFixed {
                bits,
                mantissa: psi_work.mantissa >> 64,
            },
            omega_out,
        ))
    }

    /// Naive logarithmic height `h(P) = ln(max(|x_num|, |x_den|))` and Tate
    /// canonical height diagnostic `h_hat(P) ≈ 4^{-k} h(2^k P)` (`k = 3`).
    /// Logged diagnostic ONLY — never a decision rule (`PROTOCOL.md` §4).
    pub fn canonical_height_diagnostic(&self, point: &BigQPoint) -> Result<(f64, f64), OracleError> {
        let naive = |p: &BigQPoint| -> f64 {
            match p {
                BigQPoint::Infinity => 0.0,
                BigQPoint::Affine(x, _) => {
                    let m = x.numer().abs().max(x.denom().abs());
                    let bits = m.bits();
                    if bits <= 53 {
                        (m.to_f64().unwrap_or(1.0)).max(1.0).ln()
                    } else {
                        let shift = (bits - 53) as usize;
                        let top = (&m >> shift).to_f64().unwrap_or(1.0);
                        top.ln() + (shift as f64) * std::f64::consts::LN_2
                    }
                }
            }
        };
        let h0 = naive(point);
        let mut cur = point.clone();
        for _ in 0..3 {
            cur = self.add(&cur, &cur)?;
        }
        let h_hat = naive(&cur) / 64.0;
        Ok((h0, h_hat))
    }
}

// ===========================================================================
// Stage 1/2: Dual-implementation finite-field verifier (`PROTOCOL.md` §4),
// exact order certificate, same-target Pollard rho (§9), Gaussian LA over Z/nZ,
// MLSEL cost-derived selector (§8), and GATE verdict lattice (§9).
// ===========================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FfPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FfCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &small in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n % small == 0 {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    // Deterministic Miller–Rabin witnesses for all 64-bit integers.
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow_u64(a % n, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = ((u128::from(x) * u128::from(x)) % u128::from(n)) as u64;
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn mod_pow_u64(base: u64, mut exp: u64, modulus: u64) -> u64 {
    let mut acc = 1u128;
    let mut b = u128::from(base % modulus);
    let m = u128::from(modulus);
    while exp != 0 {
        if exp & 1 == 1 {
            acc = (acc * b) % m;
        }
        exp >>= 1;
        b = (b * b) % m;
    }
    acc as u64
}

pub fn mod_inv_u64(x: u64, modulus: u64) -> Option<u64> {
    if x % modulus == 0 {
        return None;
    }
    Some(mod_pow_u64(x, modulus - 2, modulus))
}

/// Tonelli–Shanks square root mod odd prime `p`.
pub fn mod_sqrt_u64(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if mod_pow_u64(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow_u64(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q % 2 == 0 {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow_u64(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_u64(z, q, p);
    let mut t = mod_pow_u64(a, q, p);
    let mut r = mod_pow_u64(a, (q + 1) / 2, p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = ((u128::from(t) * u128::from(t)) % u128::from(p)) as u64;
        while t2 != 1 {
            t2 = ((u128::from(t2) * u128::from(t2)) % u128::from(p)) as u64;
            i += 1;
        }
        let b = mod_pow_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = ((u128::from(b) * u128::from(b)) % u128::from(p)) as u64;
        t = ((u128::from(t) * u128::from(c)) % u128::from(p)) as u64;
        r = ((u128::from(r) * u128::from(b)) % u128::from(p)) as u64;
    }
    Some(r)
}

impl FfCurve {
    pub fn norm(&self, x: i128) -> u64 {
        x.rem_euclid(i128::from(self.p)) as u64
    }

    /// Exact point count `#E(F_p)` by Legendre symbols (`PROTOCOL.md` §3 for `p < 2^24`).
    pub fn count_points_legendre(&self) -> u64 {
        let p = self.p;
        let p128 = u128::from(p);
        let a = u128::from(self.a);
        let b = u128::from(self.b);
        let exp = (p - 1) / 2;
        let mut count = 1u64; // point at infinity
        for x in 0..p {
            let x128 = u128::from(x);
            let rhs = (((x128 * x128) % p128) * x128 + a * x128 + b) % p128;
            if rhs == 0 {
                count += 1;
            } else if mod_pow_u64(rhs as u64, exp, p) == 1 {
                count += 2;
            }
        }
        count
    }

    /// Find the smallest prime `p >= start` where `Y^2 = X^3 + a X + b (mod p)`
    /// has prime order `n` and `p` does not divide `6 * disc`.
    pub fn find_prime_order_reduction(a_signed: i64, b_signed: i64, start_p: u64) -> (Self, u64, FfPoint) {
        let mut p = start_p | 1;
        loop {
            if p > 37 && is_prime_u64(p) {
                let a = i128::from(a_signed).rem_euclid(i128::from(p)) as u64;
                let b = i128::from(b_signed).rem_euclid(i128::from(p)) as u64;
                let curve = Self { p, a, b };
                if curve.is_nonsingular() {
                    let n = curve.count_points_legendre();
                    if is_prime_u64(n) {
                        // Find a generator (any affine point != O on a prime-order curve).
                        for x in 0..p {
                            let p128 = u128::from(p);
                            let x128 = u128::from(x);
                            let rhs = (((x128 * x128) % p128) * x128
                                + u128::from(a) * x128
                                + u128::from(b))
                                % p128;
                            if rhs != 0 && mod_pow_u64(rhs as u64, (p - 1) / 2, p) == 1 {
                                if let Some(y) = mod_sqrt_u64(rhs as u64, p) {
                                    let pt = FfPoint::Affine(x, y);
                                    if curve.contains(pt) {
                                        return (curve, n, pt);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            p += 2;
        }
    }

    pub fn is_nonsingular(&self) -> bool {
        let a = u128::from(self.a);
        let b = u128::from(self.b);
        let p = u128::from(self.p);
        let term1 = (4 * ((a * a % p) * a % p)) % p;
        let term2 = (27 * (b * b % p)) % p;
        (term1 + term2) % p != 0
    }

    pub fn contains(&self, pt: FfPoint) -> bool {
        match pt {
            FfPoint::Infinity => true,
            FfPoint::Affine(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let p = u128::from(self.p);
                let x = u128::from(x);
                let y = u128::from(y);
                let lhs = (y * y) % p;
                let rhs = (((x * x) % p) * x + u128::from(self.a) * x + u128::from(self.b)) % p;
                lhs == rhs
            }
        }
    }

    pub fn negate(&self, pt: FfPoint) -> FfPoint {
        match pt {
            FfPoint::Infinity => FfPoint::Infinity,
            FfPoint::Affine(x, y) => FfPoint::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    /// Implementation A: affine arithmetic with Fermat inversion + binary ladder.
    pub fn add_affine_counted(&self, p1: FfPoint, p2: FfPoint, ops: &mut u64) -> FfPoint {
        *ops += 1;
        match (p1, p2) {
            (FfPoint::Infinity, q) | (q, FfPoint::Infinity) => q,
            (FfPoint::Affine(x1, y1), FfPoint::Affine(x2, y2)) => {
                let p = u128::from(self.p);
                if x1 == x2 {
                    if y1 != y2 || y1 == 0 {
                        return FfPoint::Infinity;
                    }
                    let num = (3 * (u128::from(x1) * u128::from(x1) % p) + u128::from(self.a)) % p;
                    let den = (2 * u128::from(y1)) % p;
                    let Some(inv) = mod_inv_u64(den as u64, self.p) else {
                        return FfPoint::Infinity;
                    };
                    let lam = (num * u128::from(inv)) % p;
                    let x3 = (lam * lam + 2 * p - u128::from(x1) - u128::from(x2)) % p;
                    let y3 = (lam * (p + u128::from(x1) - x3) + p - u128::from(y1)) % p;
                    FfPoint::Affine(x3 as u64, y3 as u64)
                } else {
                    let num = (p + u128::from(y2) - u128::from(y1)) % p;
                    let den = (p + u128::from(x2) - u128::from(x1)) % p;
                    let Some(inv) = mod_inv_u64(den as u64, self.p) else {
                        return FfPoint::Infinity;
                    };
                    let lam = (num * u128::from(inv)) % p;
                    let x3 = (lam * lam + 2 * p - u128::from(x1) - u128::from(x2)) % p;
                    let y3 = (lam * (p + u128::from(x1) - x3) + p - u128::from(y1)) % p;
                    FfPoint::Affine(x3 as u64, y3 as u64)
                }
            }
        }
    }

    pub fn mul_affine_counted(&self, mut base: FfPoint, mut k: u64, ops: &mut u64) -> FfPoint {
        let mut acc = FfPoint::Infinity;
        while k != 0 {
            if k & 1 == 1 {
                acc = self.add_affine_counted(acc, base, ops);
            }
            k >>= 1;
            if k != 0 {
                base = self.add_affine_counted(base, base, ops);
            }
        }
        acc
    }

    /// Implementation B (independent backend): Jacobian projective arithmetic
    /// over `BigInt` with 4-bit windowed scalar multiplication (`PROTOCOL.md` §4).
    pub fn mul_jacobian_bigint(&self, point: FfPoint, k: u64) -> FfPoint {
        let p = BigInt::from(self.p);
        let a = BigInt::from(self.a);
        let rem = |v: BigInt| -> BigInt {
            let r = v % &p;
            if r.is_negative() {
                r + &p
            } else {
                r
            }
        };
        let double_jac = |pt: &(BigInt, BigInt, BigInt)| -> (BigInt, BigInt, BigInt) {
            if pt.2.is_zero() || pt.1.is_zero() {
                return (BigInt::one(), BigInt::one(), BigInt::zero());
            }
            let xx = rem(&pt.0 * &pt.0);
            let yy = rem(&pt.1 * &pt.1);
            let yyyy = rem(&yy * &yy);
            let zz = rem(&pt.2 * &pt.2);
            let s = rem(BigInt::from(4) * &pt.0 * &yy);
            let m = rem(BigInt::from(3) * &xx + &a * rem(&zz * &zz));
            let x3 = rem(&m * &m - BigInt::from(2) * &s);
            let y3 = rem(&m * (&s - &x3) - BigInt::from(8) * &yyyy);
            let z3 = rem(BigInt::from(2) * &pt.1 * &pt.2);
            (x3, y3, z3)
        };
        let add_jac = |p1: &(BigInt, BigInt, BigInt),
                       p2: &(BigInt, BigInt, BigInt)|
         -> (BigInt, BigInt, BigInt) {
            if p1.2.is_zero() {
                return p2.clone();
            }
            if p2.2.is_zero() {
                return p1.clone();
            }
            let z1z1 = rem(&p1.2 * &p1.2);
            let z2z2 = rem(&p2.2 * &p2.2);
            let u1 = rem(&p1.0 * &z2z2);
            let u2 = rem(&p2.0 * &z1z1);
            let s1 = rem(&p1.1 * &p2.2 * &z2z2);
            let s2 = rem(&p2.1 * &p1.2 * &z1z1);
            if u1 == u2 {
                return if s1 == s2 {
                    double_jac(p1)
                } else {
                    (BigInt::one(), BigInt::one(), BigInt::zero())
                };
            }
            let h = rem(&u2 - &u1);
            let hh = rem(&h * &h);
            let hhh = rem(&h * &hh);
            let r = rem(&s2 - &s1);
            let v = rem(&u1 * &hh);
            let x3 = rem(&r * &r - &hhh - BigInt::from(2) * &v);
            let y3 = rem(&r * (&v - &x3) - &s1 * &hhh);
            let z3 = rem(&p1.2 * &p2.2 * &h);
            (x3, y3, z3)
        };
        let FfPoint::Affine(x0, y0) = point else {
            return FfPoint::Infinity;
        };
        if k == 0 {
            return FfPoint::Infinity;
        }
        // 4-bit window table [0..16)
        let mut table = Vec::with_capacity(16);
        table.push((BigInt::one(), BigInt::one(), BigInt::zero()));
        let g = (BigInt::from(x0), BigInt::from(y0), BigInt::one());
        table.push(g.clone());
        for i in 2..16 {
            let next = add_jac(&table[i - 1], &g);
            table.push(next);
        }
        let mut acc = (BigInt::one(), BigInt::one(), BigInt::zero());
        for nibble_idx in (0..16).rev() {
            for _ in 0..4 {
                acc = double_jac(&acc);
            }
            let nib = ((k >> (nibble_idx * 4)) & 0xf) as usize;
            if nib != 0 {
                acc = add_jac(&acc, &table[nib]);
            }
        }
        if acc.2.is_zero() {
            return FfPoint::Infinity;
        }
        let z_u64 = acc.2.to_u64().unwrap_or(0);
        let z_inv = BigInt::from(mod_inv_u64(z_u64, self.p).unwrap_or(0));
        let z_inv2 = rem(&z_inv * &z_inv);
        let z_inv3 = rem(&z_inv2 * &z_inv);
        let ax = rem(&acc.0 * &z_inv2).to_u64().unwrap_or(0);
        let ay = rem(&acc.1 * &z_inv3).to_u64().unwrap_or(0);
        FfPoint::Affine(ax, ay)
    }

    /// Dual-implementation scalar multiplication check (`PROTOCOL.md` §4).
    /// Returns `Err` (Integrity-KILL) if affine and Jacobian BigInt disagree.
    pub fn mul_dual_verified(&self, point: FfPoint, k: u64) -> Result<FfPoint, OracleError> {
        let mut ops = 0u64;
        let a = self.mul_affine_counted(point, k, &mut ops);
        let b = self.mul_jacobian_bigint(point, k);
        if a != b {
            return Err(OracleError::InvalidInput(
                "Integrity-KILL: affine vs Jacobian BigInt verifier disagreement",
            ));
        }
        Ok(a)
    }

    /// Exact prime-order certificate (`PROTOCOL.md` §4):
    /// `p > 3` prime, nonsingular, `n` prime, `(p+1-n)^2 <= 4p`,
    /// `2n > p + 1 + 2*sqrt(p)` (exact integer-square test), `P != O`, `[n]P = O`.
    pub fn verify_prime_order_certificate(
        &self,
        n: u64,
        generator: FfPoint,
    ) -> Result<bool, OracleError> {
        if self.p <= 3 || !is_prime_u64(self.p) || !self.is_nonsingular() || !is_prime_u64(n) {
            return Ok(false);
        }
        let diff = (i128::from(self.p) + 1) - i128::from(n);
        if diff * diff > 4 * i128::from(self.p) {
            return Ok(false);
        }
        let lhs = 2 * i128::from(n) - i128::from(self.p) - 1;
        if lhs <= 0 || lhs * lhs <= 4 * i128::from(self.p) {
            return Ok(false);
        }
        if generator == FfPoint::Infinity || !self.contains(generator) {
            return Ok(false);
        }
        let check = self.mul_dual_verified(generator, n)?;
        Ok(check == FfPoint::Infinity)
    }

    /// Dual-verified relation check `Σ a_i F_i + b P + c Q = O`.
    pub fn verify_relation_dual(
        &self,
        n: u64,
        factor_base: &[FfPoint],
        p_gen: FfPoint,
        q_target: FfPoint,
        a_coeffs: &[i64],
        b_coeff: i64,
        c_coeff: i64,
    ) -> Result<bool, OracleError> {
        if factor_base.len() != a_coeffs.len() {
            return Err(OracleError::DimensionMismatch);
        }
        let reduce_mod_n = |v: i64| -> u64 { i128::from(v).rem_euclid(i128::from(n)) as u64 };
        let mut ops = 0u64;
        let mut sum_a = FfPoint::Infinity;
        let mut sum_b = FfPoint::Infinity;
        for (&pt, &coeff) in factor_base.iter().zip(a_coeffs) {
            let k = reduce_mod_n(coeff);
            let t_a = self.mul_affine_counted(pt, k, &mut ops);
            let t_b = self.mul_jacobian_bigint(pt, k);
            if t_a != t_b {
                return Err(OracleError::InvalidInput(
                    "Integrity-KILL: verifier disagreement in factor-base term",
                ));
            }
            sum_a = self.add_affine_counted(sum_a, t_a, &mut ops);
            sum_b = self.add_affine_counted(sum_b, t_b, &mut ops);
        }
        let tp_a = self.mul_affine_counted(p_gen, reduce_mod_n(b_coeff), &mut ops);
        let tp_b = self.mul_jacobian_bigint(p_gen, reduce_mod_n(b_coeff));
        let tq_a = self.mul_affine_counted(q_target, reduce_mod_n(c_coeff), &mut ops);
        let tq_b = self.mul_jacobian_bigint(q_target, reduce_mod_n(c_coeff));
        if tp_a != tp_b || tq_a != tq_b {
            return Err(OracleError::InvalidInput(
                "Integrity-KILL: verifier disagreement in generator/target term",
            ));
        }
        sum_a = self.add_affine_counted(sum_a, tp_a, &mut ops);
        sum_a = self.add_affine_counted(sum_a, tq_a, &mut ops);
        sum_b = self.add_affine_counted(sum_b, tp_b, &mut ops);
        sum_b = self.add_affine_counted(sum_b, tq_b, &mut ops);
        if sum_a != sum_b {
            return Err(OracleError::InvalidInput(
                "Integrity-KILL: verifier disagreement in relation sum",
            ));
        }
        Ok(sum_a == FfPoint::Infinity)
    }

    /// Relation predicates (`PROTOCOL.md` §4).
    pub fn relation_predicates(n: u64, a_coeffs: &[i64], b_coeff: i64, c_coeff: i64) -> (bool, bool, bool) {
        let m = i128::from(n);
        let a_zero = a_coeffs.iter().all(|&x| i128::from(x).rem_euclid(m) == 0);
        let b_zero = i128::from(b_coeff).rem_euclid(m) == 0;
        let c_zero = i128::from(c_coeff).rem_euclid(m) == 0;
        let is_trivial = a_zero && b_zero && c_zero;
        let is_target_informative = !c_zero;
        let is_direct = a_zero && !c_zero;
        (is_trivial, is_target_informative, is_direct)
    }

    /// Recover `x_hat = -(Σ a_i ell_i + b) * c^{-1} mod n` and verify
    /// `[x_hat]P = Q` via BOTH verifier implementations (`PROTOCOL.md` §0, §4).
    pub fn recover_and_verify_scalar(
        &self,
        n: u64,
        p_gen: FfPoint,
        q_target: FfPoint,
        factor_base_logs: &[u64],
        a_coeffs: &[i64],
        b_coeff: i64,
        c_coeff: i64,
    ) -> Result<Option<u64>, OracleError> {
        if factor_base_logs.len() != a_coeffs.len() {
            return Err(OracleError::DimensionMismatch);
        }
        let m = i128::from(n);
        let c_mod = i128::from(c_coeff).rem_euclid(m) as u64;
        let Some(c_inv) = mod_inv_u64(c_mod, n) else {
            return Ok(None);
        };
        let mut acc = i128::from(b_coeff).rem_euclid(m);
        for (&a, &ell) in a_coeffs.iter().zip(factor_base_logs) {
            let a_mod = i128::from(a).rem_euclid(m);
            acc = (acc + a_mod * i128::from(ell)) % m;
        }
        let neg_acc = (m - acc) % m;
        let x_hat = ((neg_acc * i128::from(c_inv)) % m) as u64;
        let check = self.mul_dual_verified(p_gen, x_hat)?;
        if check == q_target {
            Ok(Some(x_hat))
        } else {
            Ok(None)
        }
    }
}

/// Exact Gaussian elimination over `Z/nZ` (prime `n`).
/// Returns `(rank, Some(solution))` when `rank == cols` and system is consistent.
pub fn solve_linear_system_mod_n(
    rows: &[Vec<u64>],
    rhs: &[u64],
    cols: usize,
    n: u64,
) -> Result<(usize, Option<Vec<u64>>, u64), OracleError> {
    if rows.len() != rhs.len() || rows.iter().any(|r| r.len() != cols) {
        return Err(OracleError::DimensionMismatch);
    }
    let mut ops = 0u64;
    let m = rows.len();
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .zip(rhs)
        .map(|(r, &b)| {
            let mut row = Vec::with_capacity(cols + 1);
            row.extend(r.iter().map(|&x| x % n));
            row.push(b % n);
            row
        })
        .collect();
    let mut rank = 0usize;
    let mut pivot_cols = Vec::new();
    for col in 0..cols {
        let Some(pivot) = (rank..m).find(|&r| mat[r][col] != 0) else {
            continue;
        };
        mat.swap(rank, pivot);
        let inv = mod_inv_u64(mat[rank][col], n).ok_or(OracleError::DivisionByZero)?;
        for c in col..=cols {
            mat[rank][c] = ((u128::from(mat[rank][c]) * u128::from(inv)) % u128::from(n)) as u64;
            ops += 1;
        }
        for r in 0..m {
            if r == rank || mat[r][col] == 0 {
                continue;
            }
            let factor = mat[r][col];
            for c in col..=cols {
                let sub = (u128::from(factor) * u128::from(mat[rank][c])) % u128::from(n);
                mat[r][c] = ((u128::from(n) + u128::from(mat[r][c]) - sub) % u128::from(n)) as u64;
                ops += 1;
            }
        }
        pivot_cols.push(col);
        rank += 1;
        if rank == m {
            break;
        }
    }
    let inconsistent = (rank..m).any(|r| mat[r][cols] != 0);
    if inconsistent || rank < cols {
        return Ok((rank, None, ops));
    }
    let mut sol = vec![0u64; cols];
    for (r, &col) in pivot_cols.iter().enumerate() {
        sol[col] = mat[r][cols];
    }
    Ok((rank, Some(sol), ops))
}

/// Result of matched same-target Pollard rho (`PROTOCOL.md` §9).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PollardRhoResult {
    pub recovered_scalar: Option<u64>,
    pub group_ops: u64,
    pub steps: u64,
    pub distinguished_points_stored: usize,
    pub censored: bool,
}

/// Matched same-target Pollard rho with `r = 20` adding walk, negation map
/// (`±R` canonicalization), distinguished points, and step budget censoring.
pub fn pollard_rho_same_target(
    curve: FfCurve,
    n: u64,
    p_gen: FfPoint,
    q_target: FfPoint,
    seed: &[u8; 32],
    step_budget: u64,
) -> Result<PollardRhoResult, OracleError> {
    const R_BRANCHES: usize = 20;
    let mut rng = ChaCha20Rng::from_seed(*seed);
    let mut ops = 0u64;
    let mut branch_a = [0u64; R_BRANCHES];
    let mut branch_b = [0u64; R_BRANCHES];
    let mut branch_pts = [FfPoint::Infinity; R_BRANCHES];
    for i in 0..R_BRANCHES {
        let a = uniform_below_chacha(&mut rng, n - 1) + 1;
        let b = uniform_below_chacha(&mut rng, n - 1) + 1;
        let pa = curve.mul_affine_counted(p_gen, a, &mut ops);
        let qb = curve.mul_affine_counted(q_target, b, &mut ops);
        branch_a[i] = a;
        branch_b[i] = b;
        branch_pts[i] = curve.add_affine_counted(pa, qb, &mut ops);
    }
    let dp_bits = ((n.ilog2() / 4).max(1)).min(10);
    let dp_mask = (1u64 << dp_bits) - 1;
    let mut table: BTreeMap<u64, (u64, u64)> = BTreeMap::new();
    let mut steps = 0u64;

    // Restart walks deterministically until collision or step budget exhausted.
    while steps < step_budget {
        let mut a = uniform_below_chacha(&mut rng, n - 1) + 1;
        let mut b = uniform_below_chacha(&mut rng, n - 1) + 1;
        let pa = curve.mul_affine_counted(p_gen, a, &mut ops);
        let qb = curve.mul_affine_counted(q_target, b, &mut ops);
        let mut cur = curve.add_affine_counted(pa, qb, &mut ops);
        let max_walk = (step_budget - steps).min(8 * (1u64 << dp_bits) + 64);
        for _ in 0..max_walk {
            steps += 1;
            // Negation map canonicalization: keep y <= p/2.
            if let FfPoint::Affine(x, y) = cur {
                if y > curve.p / 2 {
                    cur = FfPoint::Affine(x, curve.p - y);
                    a = (n - a) % n;
                    b = (n - b) % n;
                }
                if (x & dp_mask) == 0 {
                    if let Some(&(prev_a, prev_b)) = table.get(&x) {
                        let db = (n + b - prev_b) % n;
                        if db != 0 {
                            let da = (n + prev_a - a) % n;
                            if let Some(inv_db) = mod_inv_u64(db, n) {
                                let cand = ((u128::from(da) * u128::from(inv_db)) % u128::from(n)) as u64;
                                if curve.mul_dual_verified(p_gen, cand)? == q_target {
                                    return Ok(PollardRhoResult {
                                        recovered_scalar: Some(cand),
                                        group_ops: ops,
                                        steps,
                                        distinguished_points_stored: table.len(),
                                        censored: false,
                                    });
                                }
                            }
                        }
                        break;
                    } else {
                        table.insert(x, (a, b));
                    }
                }
                let idx = (x as usize) % R_BRANCHES;
                cur = curve.add_affine_counted(cur, branch_pts[idx], &mut ops);
                a = (a + branch_a[idx]) % n;
                b = (b + branch_b[idx]) % n;
            } else {
                // Hit O directly: [a]P + [b]Q = O.
                if b != 0 {
                    if let Some(inv_b) = mod_inv_u64(b, n) {
                        let cand = ((u128::from((n - a) % n) * u128::from(inv_b)) % u128::from(n)) as u64;
                        if curve.mul_dual_verified(p_gen, cand)? == q_target {
                            return Ok(PollardRhoResult {
                                recovered_scalar: Some(cand),
                                group_ops: ops,
                                steps,
                                distinguished_points_stored: table.len(),
                                censored: false,
                            });
                        }
                    }
                }
                break;
            }
        }
    }
    Ok(PollardRhoResult {
        recovered_scalar: None,
        group_ops: ops,
        steps,
        distinguished_points_stored: table.len(),
        censored: true,
    })
}

/// Full v0.2 MLSEL cost model (`PROTOCOL.md` §8).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MlFullCostModel {
    pub s0_residual_setup: f64,
    pub s1_residual_setup: f64,
    pub c_train: f64,
    pub k0_generated: f64,
    pub k1_scored: f64,
    pub c_gen: f64,
    pub c_inf: f64,
    pub c_try: f64,
    pub relations_required: f64,
    pub p0_ub: f64,
    pub pi_lb: f64,
    pub la0: f64,
    pub d0: f64,
    pub la1: f64,
    pub d1: f64,
}

impl MlFullCostModel {
    pub fn c0(&self) -> f64 {
        if self.p0_ub <= 0.0 {
            return f64::INFINITY;
        }
        self.s0_residual_setup
            + self.k0_generated * self.c_gen
            + self.relations_required * self.c_try / self.p0_ub
            + self.la0
            + self.d0
    }

    pub fn c1(&self) -> f64 {
        if self.pi_lb <= 0.0 {
            return f64::INFINITY;
        }
        self.s1_residual_setup
            + self.c_train
            + self.k1_scored * (self.c_gen + self.c_inf)
            + self.relations_required * self.c_try / self.pi_lb
            + self.la1
            + self.d1
    }
}

/// Deterministic L2-regularized logistic regression for MLSEL (`PROTOCOL.md` §8).
#[derive(Clone, Debug)]
pub struct LogisticSelector {
    pub weights: Vec<f64>,
    pub bias: f64,
    pub training_ops: u64,
}

impl LogisticSelector {
    pub fn train(features: &[Vec<f64>], labels: &[bool], epochs: usize, lr: f64, l2: f64) -> Self {
        let d = features.first().map_or(0, Vec::len);
        let mut weights = vec![0.0f64; d];
        let mut bias = 0.0f64;
        let mut ops = 0u64;
        if features.is_empty() || d == 0 {
            return Self {
                weights,
                bias,
                training_ops: ops,
            };
        }
        let n = features.len() as f64;
        for _ in 0..epochs {
            let mut grad_w = vec![0.0f64; d];
            let mut grad_b = 0.0f64;
            for (x, &y) in features.iter().zip(labels) {
                let mut z = bias;
                for j in 0..d {
                    z += weights[j] * x[j];
                    ops += 2;
                }
                let p = 1.0 / (1.0 + (-z.clamp(-30.0, 30.0)).exp());
                let err = p - if y { 1.0 } else { 0.0 };
                grad_b += err;
                for j in 0..d {
                    grad_w[j] += err * x[j];
                    ops += 2;
                }
            }
            bias -= lr * (grad_b / n);
            for j in 0..d {
                weights[j] -= lr * (grad_w[j] / n + l2 * weights[j]);
                ops += 3;
            }
        }
        Self {
            weights,
            bias,
            training_ops: ops,
        }
    }

    pub fn score(&self, x: &[f64]) -> (f64, u64) {
        let mut z = self.bias;
        let mut ops = 1u64;
        for (w, &xi) in self.weights.iter().zip(x) {
            z += w * xi;
            ops += 2;
        }
        (1.0 / (1.0 + (-z.clamp(-30.0, 30.0)).exp()), ops)
    }
}

/// GATE verdict lattice (`PROTOCOL.md` §9):
/// `IntegrityKill < CostKill < Inconclusive < Equiv < Support`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum GateVerdict {
    IntegrityKill = 0,
    CostKill = 1,
    Inconclusive = 2,
    Equiv = 3,
    SupportConstant = 4,
    SupportExponent = 5,
}

impl GateVerdict {
    pub fn meet(self, other: Self) -> Self {
        self.min(other)
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::IntegrityKill => "Integrity-KILL",
            Self::CostKill => "Cost-KILL",
            Self::Inconclusive => "INCONCLUSIVE",
            Self::Equiv => "EQUIV",
            Self::SupportConstant => "SUPPORT-constant",
            Self::SupportExponent => "SUPPORT-exponent",
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct GateInputs {
    pub integrity_violation: bool,
    pub empirical_null_computable: bool,
    pub xfer_test_failed: bool,
    pub recoveries_at_sizes: [u64; 3],
    pub q95_thresholds: [u64; 3],
    pub s_min_thresholds: [u64; 3],
    pub rho_cost_by_size: [f64; 3],
    pub exponent_strictly_better: bool,
    pub exponent_overlap: bool,
}

/// Total, decidable top-down §9 verdict evaluator.
pub fn evaluate_gate_verdict(input: GateInputs) -> GateVerdict {
    if input.integrity_violation {
        return GateVerdict::IntegrityKill;
    }
    if input.xfer_test_failed
        || input.rho_cost_by_size[2] <= 0.25
        || input
            .recoveries_at_sizes
            .iter()
            .zip(&input.q95_thresholds)
            .any(|(&s, &q95)| s <= q95)
    {
        return GateVerdict::CostKill;
    }
    if !input.empirical_null_computable {
        return GateVerdict::Inconclusive;
    }
    let all_s_min = input
        .recoveries_at_sizes
        .iter()
        .zip(&input.s_min_thresholds)
        .all(|(&s, &s_min)| s >= s_min);
    if all_s_min {
        if input.exponent_strictly_better {
            return GateVerdict::SupportExponent;
        }
        if input.rho_cost_by_size.iter().all(|&r| r >= 4.0) {
            return GateVerdict::SupportConstant;
        }
    }
    if input.rho_cost_by_size.iter().all(|&r| r > 0.25 && r < 4.0) && input.exponent_overlap {
        return GateVerdict::Equiv;
    }
    GateVerdict::Inconclusive
}

/// Exact binomial thresholds `(q95, s_min)` for `Bin(n, p0)` (`PROTOCOL.md` §9):
/// `q95 = least q with P[S <= q] >= 0.95`, `s_min = least s with P[S >= s] < 1e-6`.
pub fn binomial_gate_thresholds(n: u64, p0: f64) -> (u64, u64) {
    let mut pmf = vec![0.0f64; (n + 1) as usize];
    let q = 1.0 - p0;
    let mut comb = 1.0f64;
    for k in 0..=n {
        if k > 0 {
            comb *= (n - k + 1) as f64 / k as f64;
        }
        pmf[k as usize] = comb * p0.powi(k as i32) * q.powi((n - k) as i32);
    }
    let mut cdf = 0.0f64;
    let mut q95 = n;
    for k in 0..=n {
        cdf += pmf[k as usize];
        if cdf >= 0.95 {
            q95 = k;
            break;
        }
    }
    let mut tail = 0.0f64;
    let mut s_min = n + 1;
    for k in (0..=n).rev() {
        tail += pmf[k as usize];
        if tail >= 1e-6 {
            s_min = k + 1;
            break;
        }
    }
    (q95, s_min)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn three_torsion_fixture() -> (RationalCurve, RationalPoint) {
        (
            RationalCurve::from_i64(0, 1).unwrap(),
            RationalPoint::from_i64(0, 1),
        )
    }

    #[test]
    fn rational_normalization_and_arithmetic_kat() {
        let value = Rational::new(-6, -8).unwrap();
        assert_eq!(value, Rational::new(3, 4).unwrap());
        assert_eq!(value.to_string(), "3/4");
        assert_eq!(
            value.checked_add(Rational::new(1, 4).unwrap()).unwrap(),
            Rational::one()
        );
        assert_eq!(
            value.checked_sub(Rational::one()).unwrap(),
            Rational::new(-1, 4).unwrap()
        );
        assert_eq!(
            value.checked_mul(Rational::new(2, 3).unwrap()).unwrap(),
            Rational::new(1, 2).unwrap()
        );
        assert_eq!(
            value.checked_div(Rational::new(3, 2).unwrap()).unwrap(),
            Rational::new(1, 2).unwrap()
        );
        assert_eq!(Rational::new(0, i128::MIN).unwrap(), Rational::zero());
        assert_eq!(Rational::new(1, 0), Err(OracleError::DivisionByZero));
        assert_eq!(
            Rational::from_integer(i128::MIN).checked_neg(),
            Err(OracleError::ArithmeticOverflow)
        );
    }

    #[test]
    fn exact_curve_addition_and_scalar_kat() {
        let (curve, point) = three_torsion_fixture();
        let doubled = curve.scalar_mul(2, point).unwrap();
        assert_eq!(doubled, RationalPoint::from_i64(0, -1));
        assert_eq!(curve.add(point, doubled).unwrap(), RationalPoint::Infinity);
        assert_eq!(curve.scalar_mul(3, point).unwrap(), RationalPoint::Infinity);
        assert_eq!(
            curve.scalar_mul(-1, point).unwrap(),
            RationalPoint::from_i64(0, -1)
        );
        assert_eq!(curve.scalar_mul(i64::MIN, point).unwrap(), point);
        assert!(matches!(
            RationalCurve::from_i64(0, 0),
            Err(OracleError::SingularCurve)
        ));
    }

    #[test]
    fn relation_and_arbitrary_target_certificates_are_exact() {
        let (curve, point) = three_torsion_fixture();
        let doubled = curve.scalar_mul(2, point).unwrap();
        let certificate = certify_relation(&curve, &[point], &[3]).unwrap();
        assert_eq!(certificate.support, 1);
        assert_eq!(certificate.l1_norm, 3);
        assert_eq!(certificate.squared_l2_norm, 9);
        certify_target_decomposition(&curve, &[point], &[2], doubled).unwrap();
        assert!(certify_relation(&curve, &[point], &[2]).is_err());
        assert!(certify_target_decomposition(&curve, &[point], &[1], doubled).is_err());
    }

    #[test]
    fn integral_and_differential_predicates_kat() {
        let (curve, point) = three_torsion_fixture();
        let integral = evaluate_integral_predicate(&curve, point).unwrap();
        assert!(integral.passed);
        assert!(
            !evaluate_integral_predicate(&curve, RationalPoint::Infinity)
                .unwrap()
                .passed
        );
        let doubled = curve.scalar_mul(2, point).unwrap();
        assert!(
            evaluate_differential_predicate(&curve, point, doubled, point)
                .unwrap()
                .passed
        );
        assert!(
            !evaluate_differential_predicate(&curve, point, doubled, doubled)
                .unwrap()
                .passed
        );

        let fractional_curve =
            RationalCurve::new(Rational::zero(), Rational::new(1, 8).unwrap()).unwrap();
        let fractional_point =
            RationalPoint::affine(Rational::new(1, 2).unwrap(), Rational::new(1, 2).unwrap());
        assert!(
            !evaluate_integral_predicate(&fractional_curve, fractional_point)
                .unwrap()
                .passed
        );
    }

    #[test]
    fn exact_lll_preserves_unimodular_image_and_conditions() {
        let input = vec![vec![100, 0], vec![1, 1]];
        let output = exact_lll_reduce(&input, 10_000).unwrap();
        assert!(output.certify(&input).unwrap());
        assert!(output.reduced_basis[0].iter().map(|x| x * x).sum::<i64>() <= 2);
        assert!(exact_lll_reduce(&[vec![1, 2], vec![2, 4]], 100).is_err());
        assert!(exact_lll_reduce(&input, 0).is_err());
    }

    #[test]
    fn supplied_height_data_only_proposes_exactly_certified_relation() {
        let (curve, point) = three_torsion_fixture();
        let doubled = curve.scalar_mul(2, point).unwrap();
        let data = HeightPairingData::new(vec![1.0, 2.0], vec![vec![1.0, 0.5], vec![0.5, 1.0]], 53)
            .unwrap();
        let experiment =
            run_height_pairing_experiment(&curve, &[point, doubled], data, 100, 10_000).unwrap();
        assert!(experiment.lll.certify(&experiment.lattice).unwrap());
        assert!(experiment.certified_relations.iter().any(|certificate| {
            certificate.coefficients == vec![2, -1] || certificate.coefficients == vec![-2, 1]
        }));
        assert_eq!(
            experiment.data.approximate_norm_squared(&[2, -1]).unwrap(),
            3.0
        );
    }

    #[test]
    fn height_input_validation_rejects_malformed_data() {
        assert!(HeightPairingData::new(vec![f64::NAN], vec![vec![1.0]], 53).is_err());
        assert!(HeightPairingData::new(vec![1.0], vec![vec![1.0, 0.0]], 53).is_err());
        assert!(
            HeightPairingData::new(vec![1.0, 2.0], vec![vec![1.0, 0.2], vec![0.3, 1.0]], 53)
                .is_err()
        );
    }

    #[test]
    fn deterministic_features_labels_and_confusion_kat() {
        assert_eq!(
            relation_features(&[0, -3, 2]).unwrap(),
            vec![2.0, 5.0, 13.0, 3.0]
        );
        let positive = RecoveryEvidence {
            exact_relation: true,
            exact_target: true,
            independent_finite_field_relation: true,
            independent_scalar: true,
        };
        assert!(positive.verified_for(MlLabelKind::Recovery));
        assert!(!RecoveryEvidence {
            independent_scalar: false,
            ..positive
        }
        .verified_for(MlLabelKind::Recovery));
        assert!(RecoveryEvidence {
            independent_scalar: false,
            ..positive
        }
        .verified_for(MlLabelKind::VerifiedUsefulRelation));
        let confusion =
            binary_confusion(&[true, true, false, false], &[true, false, true, false]).unwrap();
        assert_eq!(confusion.true_positive, 1);
        assert_eq!(confusion.true_negative, 1);
        assert_eq!(confusion.balanced_accuracy(), Some(0.5));
    }

    #[test]
    fn split_is_class_disjoint_and_null_preserves_class_counts() {
        let mut samples = Vec::new();
        for class_id in 0..6u64 {
            for index in 0..8 {
                samples.push(RelationSample::new(class_id, vec![index as f64], index < 4).unwrap());
            }
        }
        let split = class_disjoint_split(&samples, 2, 3, 42).unwrap();
        assert_eq!(split, class_disjoint_split(&samples, 2, 3, 42).unwrap());
        assert!(!split.train_indices.is_empty());
        assert!(!split.test_indices.is_empty());
        let train: BTreeSet<u64> = split
            .train_indices
            .iter()
            .map(|&index| samples[index].class_id)
            .collect();
        let test: BTreeSet<u64> = split
            .test_indices
            .iter()
            .map(|&index| samples[index].class_id)
            .collect();
        assert!(train.is_disjoint(&test));

        let null = shuffled_null_control(&samples, 99).unwrap();
        assert_eq!(null, shuffled_null_control(&samples, 99).unwrap());
        for class_id in 0..6u64 {
            let original = samples
                .iter()
                .filter(|sample| sample.class_id == class_id && sample.label)
                .count();
            let shuffled = null
                .iter()
                .filter(|sample| sample.class_id == class_id && sample.label)
                .count();
            assert_eq!(original, shuffled);
        }
    }

    #[test]
    fn cost_accounting_and_required_lift_kat() {
        let baseline = PipelineCost {
            setup_ops: 10,
            successful_candidate_ops: 30,
            failed_candidate_ops: 50,
            linear_algebra_ops: 10,
            memory_bytes: 4096,
            ..PipelineCost::default()
        };
        let candidate = PipelineCost {
            training_ops: 20,
            inference_ops: 5,
            failed_candidate_ops: 20,
            descent_ops: 5,
            memory_bytes: 8192,
            ..PipelineCost::default()
        };
        let lift = cost_lift(baseline, candidate);
        assert_eq!(lift.baseline_ops, 100);
        assert_eq!(lift.candidate_ops, 50);
        assert_eq!(lift.baseline_over_candidate, Some(2.0));
        assert_eq!(lift.candidate_memory_bytes, 8192);
        assert_eq!(legacy_lift_unused(100, 25, 10, 50).unwrap(), Some(5.0));
        assert_eq!(legacy_lift_unused(100, 5, 10, 50).unwrap(), None);
        assert!(legacy_lift_unused(100, 25, 0, 50).is_err());
    }

    #[test]
    fn agm_elliptic_log_homomorphism_on_37a1_389a1_5077a1() {
        // Verify genuine AGM-computed ψ(2(P+Q)) ≡ ψ(2P) + ψ(2Q) (mod ω₁) to > 200 bits.
        let bits = 256u32;
        let cases: [(&str, i64, i64, (i64, i64), (i64, i64)); 3] = [
            ("37a1", -16, 16, (0, 4), (0, 4)),
            ("389a1", -3024, 46224, (-24, 324), (12, 108)),
            ("5077a1", -112, 400, (-8, 28), (-4, 28)),
        ];
        for (label, a, b, (x1, y1), (x2, y2)) in cases {
            let curve = BigShortWeierstrass::new(a, b, 1 << 20).unwrap();
            let p = BigQPoint::Affine(
                Ratio::from_integer(BigInt::from(x1)),
                Ratio::from_integer(BigInt::from(y1)),
            );
            let q = BigQPoint::Affine(
                Ratio::from_integer(BigInt::from(x2)),
                Ratio::from_integer(BigInt::from(y2)),
            );
            let pq = curve.add(&p, &q).unwrap();
            let (psi_p, omega) = curve.elliptic_log_doubled(&p, bits).unwrap();
            let (psi_q, _) = curve.elliptic_log_doubled(&q, bits).unwrap();
            let (psi_pq, _) = curve.elliptic_log_doubled(&pq, bits).unwrap();
            let mut diff = psi_p.add(&psi_q).sub(&psi_pq).mantissa;
            while diff.is_negative() {
                diff += &omega.mantissa;
            }
            diff %= &omega.mantissa;
            let dist = diff.clone().min(&omega.mantissa - &diff);
            assert!(
                dist < (BigInt::one() << 20),
                "{label}: elliptic log homomorphism residual too large: {dist}"
            );
            // Canonical height diagnostic: h_hat(2P) ≈ 4 * h_hat(P).
            let (_, h_p) = curve.canonical_height_diagnostic(&p).unwrap();
            let (_, h_2p) = curve.canonical_height_diagnostic(&curve.add(&p, &p).unwrap()).unwrap();
            assert!(h_p > 0.0 && h_2p > h_p, "{label}: height diagnostic failed");
        }
    }

    #[test]
    fn dual_ff_verifier_order_cert_rho_and_la_recovery_kat() {
        // 37a1 short model Y^2 = X^3 - 16X + 16 reduced mod smallest prime >= 1009 with prime order.
        let (curve, n, p_gen) = FfCurve::find_prime_order_reduction(-16, 16, 1009);
        assert!(curve.verify_prime_order_certificate(n, p_gen).unwrap());
        let secret_x = 347u64 % (n - 1) + 1;
        let q_target = curve.mul_dual_verified(p_gen, secret_x).unwrap();
        let rho = pollard_rho_same_target(curve, n, p_gen, q_target, &[7u8; 32], 50_000).unwrap();
        assert_eq!(rho.recovered_scalar, Some(secret_x));
        assert!(!rho.censored);

        // Exact LA over Z/nZ recovering 2 factor-base logs and target scalar.
        let f0 = curve.mul_dual_verified(p_gen, 19).unwrap();
        let f1 = curve.mul_dual_verified(p_gen, 83).unwrap();
        assert!(curve
            .verify_relation_dual(n, &[f0, f1], p_gen, q_target, &[1, 0], -19, 0)
            .unwrap());
        assert!(curve
            .verify_relation_dual(n, &[f0, f1], p_gen, q_target, &[1, 2], -185, 0)
            .unwrap());
        let (rank, sol, _ops) =
            solve_linear_system_mod_n(&[vec![1, 0], vec![1, 2]], &[19, 185], 2, n).unwrap();
        assert_eq!(rank, 2);
        let logs = sol.unwrap();
        assert_eq!(logs, vec![19, 83]);
        // Relation: 1*F0 + 1*F1 + (secret_x - 102)*P - 1*Q = O.
        let b_coeff = (secret_x as i64) - 102;
        assert!(curve
            .verify_relation_dual(n, &[f0, f1], p_gen, q_target, &[1, 1], b_coeff, -1)
            .unwrap());
        let recovered = curve
            .recover_and_verify_scalar(n, p_gen, q_target, &logs, &[1, 1], b_coeff, -1)
            .unwrap();
        assert_eq!(recovered, Some(secret_x));
    }

    #[test]
    fn gate_verdict_lattice_and_binomial_thresholds_kat() {
        let p0 = 1.0 - (-std::f64::consts::PI * 0.25 * 0.25 / 4.0).exp();
        let (q95, s_min) = binomial_gate_thresholds(40, p0);
        assert_eq!(q95, 4);
        assert_eq!(s_min, 12);
        let kill = evaluate_gate_verdict(GateInputs {
            integrity_violation: true,
            empirical_null_computable: true,
            xfer_test_failed: false,
            recoveries_at_sizes: [40, 40, 40],
            q95_thresholds: [4, 4, 4],
            s_min_thresholds: [12, 12, 12],
            rho_cost_by_size: [10.0, 10.0, 10.0],
            exponent_strictly_better: true,
            exponent_overlap: false,
        });
        assert_eq!(kill, GateVerdict::IntegrityKill);
        assert_eq!(
            GateVerdict::SupportExponent.meet(GateVerdict::CostKill),
            GateVerdict::CostKill
        );
        // Zero-recovery control: C_rec = +inf -> rho_cost = 0.0 -> Cost-KILL.
        let zero_rec = evaluate_gate_verdict(GateInputs {
            integrity_violation: false,
            empirical_null_computable: true,
            xfer_test_failed: false,
            recoveries_at_sizes: [0, 0, 0],
            q95_thresholds: [4, 4, 4],
            s_min_thresholds: [12, 12, 12],
            rho_cost_by_size: [0.0, 0.0, 0.0],
            exponent_strictly_better: false,
            exponent_overlap: false,
        });
        assert_eq!(zero_rec, GateVerdict::CostKill);
    }

    #[test]
    fn exceptional_branches_zero_rank_censoring_and_2isogeny_xfer() {
        let (curve, n, p_gen) = FfCurve::find_prime_order_reduction(-16, 16, 1009);
        // 1. Exceptional branches: infinity, repeated abscissae P + (-P) = O, coincident target Q = P, wrong sign.
        let mut ops = 0u64;
        let neg_p = curve.negate(p_gen);
        assert_eq!(curve.add_affine_counted(p_gen, neg_p, &mut ops), FfPoint::Infinity);
        assert_eq!(curve.mul_dual_verified(FfPoint::Infinity, 17).unwrap(), FfPoint::Infinity);
        assert_eq!(curve.mul_dual_verified(p_gen, 0).unwrap(), FfPoint::Infinity);
        assert_eq!(
            curve.recover_and_verify_scalar(n, p_gen, p_gen, &[], &[], -1, 1).unwrap(),
            Some(1)
        );
        assert_eq!(
            curve.recover_and_verify_scalar(n, p_gen, p_gen, &[], &[], 1, 1).unwrap(),
            None
        );

        // 2. Zero-rank / underdetermined LA control: dependent rows return rank < cols and None.
        let (rank, sol, _) =
            solve_linear_system_mod_n(&[vec![2, 4], vec![4, 8]], &[6, 12], 2, n).unwrap();
        assert_eq!(rank, 1);
        assert_eq!(sol, None);

        // 3. Right-censored Pollard rho control: tiny step budget returns censored=true.
        let q = curve.mul_dual_verified(p_gen, 521 % (n - 1) + 1).unwrap();
        let censored = pollard_rho_same_target(curve, n, p_gen, q, &[99u8; 32], 1).unwrap();
        assert!(censored.censored);
        assert_eq!(censored.recovered_scalar, None);

        // 4. Cross-model 2-isogeny transfer check: E: y^2 = x^3 + a*x over F_1009 with 2-torsion T=(0,0).
        // Vélu 2-isogeny phi(x,y) = (x + a/x, y*(1 - a/x^2)) to E': y'^2 = x'^3 - 4a*x'.
        let p = 1009u64;
        let a = 5u64;
        let e1 = FfCurve { p, a, b: 0 };
        let e2 = FfCurve {
            p,
            a: (p - (4 * a) % p) % p,
            b: 0,
        };
        let phi = |pt: FfPoint| -> FfPoint {
            match pt {
                FfPoint::Infinity => FfPoint::Infinity,
                FfPoint::Affine(0, 0) => FfPoint::Infinity,
                FfPoint::Affine(x, y) => {
                    let x_inv = mod_inv_u64(x, p).unwrap();
                    let p128 = u128::from(p);
                    let x2_inv = (u128::from(x_inv) * u128::from(x_inv)) % p128;
                    let xp = (u128::from(x) + u128::from(a) * u128::from(x_inv)) % p128;
                    let factor = (p128 + 1 - (u128::from(a) * x2_inv) % p128) % p128;
                    let yp = (u128::from(y) * factor) % p128;
                    FfPoint::Affine(xp as u64, yp as u64)
                }
            }
        };
        // Find two affine points P1, P2 on E1 and verify phi(P1 + P2) == phi(P1) + phi(P2) on E2.
        let mut pts = Vec::new();
        for x in 1..p {
            let rhs = ((u128::from(x) * u128::from(x) % u128::from(p)) * u128::from(x)
                + u128::from(a) * u128::from(x))
                % u128::from(p);
            if let Some(y) = mod_sqrt_u64(rhs as u64, p) {
                if y != 0 {
                    pts.push(FfPoint::Affine(x, y));
                    if pts.len() == 2 {
                        break;
                    }
                }
            }
        }
        let sum_e1 = e1.add_affine_counted(pts[0], pts[1], &mut ops);
        let lhs = phi(sum_e1);
        let rhs = e2.add_affine_counted(phi(pts[0]), phi(pts[1]), &mut ops);
        assert!(e2.contains(lhs));
        assert_eq!(lhs, rhs);
    }
}
