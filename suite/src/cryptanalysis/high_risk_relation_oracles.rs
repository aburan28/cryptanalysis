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

/// Recovery labels require all applicable exact and independent checks.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RecoveryEvidence {
    pub exact_relation: bool,
    pub exact_target: bool,
    pub independent_finite_field_relation: bool,
    pub independent_scalar: bool,
}

impl RecoveryEvidence {
    pub const fn label(self) -> bool {
        self.exact_relation
            && self.exact_target
            && self.independent_finite_field_relation
            && self.independent_scalar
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

/// Split whole classes after ordering them by a frozen SplitMix64 key.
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
    classes.sort_by_key(|&class_id| (splitmix64(seed ^ class_id), class_id));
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
    for (class_id, indices) in by_class {
        let mut rng = SplitMix64(seed ^ class_id ^ 0x4e55_4c4c_5355_4646);
        for position in (1..indices.len()).rev() {
            let other = uniform_below(&mut rng, (position + 1) as u64) as usize;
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

/// Required multiplicative selector lift in an explicit expected-success model.
///
/// The baseline has success probability `p` per candidate.  Selection is
/// assumed to multiply it by `L`.  Overhead is converted to an equivalent
/// number of withheld selected candidates using ceiling division.  Matching
/// the baseline's expected successes from `baseline_candidates` therefore
/// requires `L = baseline_candidates / effective_selected_candidates`.
/// `Ok(None)` means overhead consumes the entire selected budget, so no finite
/// lift can break even in this model.  This is a cost calculator, not a claim
/// that any selector achieves the required lift.
pub fn required_selection_lift(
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

#[derive(Clone, Copy, Debug)]
struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut value = self.0;
        value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        value ^ (value >> 31)
    }
}

fn splitmix64(seed: u64) -> u64 {
    SplitMix64(seed).next()
}

fn uniform_below(rng: &mut SplitMix64, bound: u64) -> u64 {
    debug_assert!(bound > 0);
    let threshold = bound.wrapping_neg() % bound;
    loop {
        let value = rng.next();
        if value >= threshold {
            return value % bound;
        }
    }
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
        assert!(positive.label());
        assert!(!RecoveryEvidence {
            independent_scalar: false,
            ..positive
        }
        .label());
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
        assert_eq!(required_selection_lift(100, 25, 10, 50).unwrap(), Some(5.0));
        assert_eq!(required_selection_lift(100, 5, 10, 50).unwrap(), None);
        assert!(required_selection_lift(100, 25, 0, 50).is_err());
    }
}
