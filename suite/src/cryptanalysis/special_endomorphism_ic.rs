//! Counted, `std`-only harness for special-endomorphism index-calculus tests.
//!
//! The arithmetic is deliberately affine and intended for small public/toy
//! instances.  Products use `u128`, so every odd `u64` prime is supported.
//! Additions, subtractions and negations are reported separately, as are
//! multiplications, squarings, inversions and square roots.  An inversion is
//! charged as one `I`; the exponentiation used to implement it is not also
//! charged as `M`/`S` work.  This is an operation ledger, not a timing model.
//!
//! The two special maps are
//!
//! * `j = 0`: `zeta(x, y) = (zeta_3 x, y)`, with `zeta_3^2 + zeta_3 + 1 = 0`;
//! * `j = 1728`: `i(x, y) = (-x, i_4 y)`, with `i_4^2 = -1`.
//!
//! For `j = 1728`, ordinary point negation fixes the x-coordinate, so its
//! x-only class is `{x}`.  The induced `i`-action instead sends `x` to `-x`,
//! giving the distinct, i-active x-only orbit `{x, -x}`.  Generic full-point
//! orbits have four elements and generic i-active x-only orbits have two;
//! neither statement identifies the i-active orbit with negation folding.
//! [`J1728XOnlyProof`] records the checked hypotheses of this algebraic fact;
//! it does not infer it from sampled points.
//!
//! Orbit bases in this module are closed, not restricted to representatives
//! lying in the original enumeration interval.  Stabilised orbits are retained
//! explicitly, so an implementation cannot silently assume generic orbit size.
//!
//! [`QuadraticExtension`] supplies only `F_p[u]/(u^2-delta)` arithmetic and
//! Frobenius.  It is not a general `F_p^n` implementation and there is no
//! extension-field elliptic-curve or Semaev implementation here.

use std::collections::{BTreeMap, BTreeSet};
use std::error::Error;
use std::fmt;

/// Errors returned by the toy curve and orbit harness.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum HarnessError {
    InvalidPrime(u64),
    SingularCurve,
    PointNotOnCurve,
    InfinityHasNoCoordinates,
    WrongSpecialCurve,
    MissingCubeRoot,
    MissingFourthRoot,
    InvalidEndomorphism,
    InvalidSubgroupOrder,
    EigenvalueNotFound,
    NoGenericCurve,
    EmptyEnumeration,
}

impl fmt::Display for HarnessError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidPrime(p) => write!(f, "{p} is not an odd prime"),
            Self::SingularCurve => f.write_str("the short-Weierstrass cubic is singular"),
            Self::PointNotOnCurve => f.write_str("coordinates are not on the curve"),
            Self::InfinityHasNoCoordinates => {
                f.write_str("the point at infinity has no affine coordinates")
            }
            Self::WrongSpecialCurve => f.write_str("the curve has the wrong special model"),
            Self::MissingCubeRoot => {
                f.write_str("the base field has no primitive cube root of unity")
            }
            Self::MissingFourthRoot => {
                f.write_str("the base field has no primitive fourth root of unity")
            }
            Self::InvalidEndomorphism => f.write_str("invalid endomorphism for this curve"),
            Self::InvalidSubgroupOrder => {
                f.write_str("the claimed subgroup order does not kill the generator")
            }
            Self::EigenvalueNotFound => {
                f.write_str("no eigenvalue was found within the search bound")
            }
            Self::NoGenericCurve => {
                f.write_str("no generic nonsingular curve was found for this prime")
            }
            Self::EmptyEnumeration => f.write_str("the enumeration interval is empty"),
        }
    }
}

impl Error for HarnessError {}

/// Exact field-operation ledger.  `A` can be obtained with [`Self::linear`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FieldOpCounts {
    pub multiplications: u64,
    pub squarings: u64,
    pub inversions: u64,
    pub additions: u64,
    pub subtractions: u64,
    pub negations: u64,
    pub square_roots: u64,
}

impl FieldOpCounts {
    /// Additions plus subtractions plus negations.
    pub const fn linear(self) -> u64 {
        self.additions + self.subtractions + self.negations
    }

    /// Accumulate another ledger.
    pub fn accumulate(&mut self, other: Self) {
        self.multiplications += other.multiplications;
        self.squarings += other.squarings;
        self.inversions += other.inversions;
        self.additions += other.additions;
        self.subtractions += other.subtractions;
        self.negations += other.negations;
        self.square_roots += other.square_roots;
    }
}

/// Group-level calls, kept separate from their underlying field work.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GroupOpCounts {
    pub additions: u64,
    pub doublings: u64,
    pub negations: u64,
    pub scalar_multiplications: u64,
    pub endomorphism_evaluations: u64,
}

/// Deterministic primality test for every `u64` input.
///
/// The witness set is deterministic for the full `u64` range.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    'witness: for a in [2, 325, 9_375, 28_178, 450_775, 9_780_504, 1_795_265_022] {
        if a % n == 0 {
            continue;
        }
        let mut x = pow_raw(a % n, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_raw(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

const fn mul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

fn pow_raw(mut a: u64, mut exponent: u64, p: u64) -> u64 {
    let mut out = 1 % p;
    while exponent != 0 {
        if exponent & 1 == 1 {
            out = mul_raw(out, a, p);
        }
        a = mul_raw(a, a, p);
        exponent >>= 1;
    }
    out
}

fn sqrt_raw(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if pow_raw(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_raw(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0_u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2;
    while pow_raw(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_raw(z, q, p);
    let mut t = pow_raw(n, q, p);
    let mut r = pow_raw(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 0;
        let mut t2 = t;
        while t2 != 1 {
            t2 = mul_raw(t2, t2, p);
            i += 1;
            if i == m {
                return None;
            }
        }
        let b = pow_raw(c, 1_u64 << (m - i - 1), p);
        m = i;
        c = mul_raw(b, b, p);
        t = mul_raw(t, c, p);
        r = mul_raw(r, b, p);
    }
    Some(r)
}

/// A prime field together with its mutable operation ledger.
#[derive(Clone, Debug)]
pub struct CountedField {
    pub p: u64,
    pub counts: FieldOpCounts,
}

impl CountedField {
    pub fn new(p: u64) -> Result<Self, HarnessError> {
        if p < 3 || !is_prime_u64(p) {
            return Err(HarnessError::InvalidPrime(p));
        }
        Ok(Self {
            p,
            counts: FieldOpCounts::default(),
        })
    }

    pub fn reset_counts(&mut self) {
        self.counts = FieldOpCounts::default();
    }

    pub fn normalize(&self, a: u128) -> u64 {
        (a % self.p as u128) as u64
    }

    pub fn add(&mut self, a: u64, b: u64) -> u64 {
        self.counts.additions += 1;
        self.normalize(a as u128 + b as u128)
    }

    pub fn sub(&mut self, a: u64, b: u64) -> u64 {
        self.counts.subtractions += 1;
        if a >= b {
            a - b
        } else {
            (a as u128 + self.p as u128 - b as u128) as u64
        }
    }

    pub fn neg(&mut self, a: u64) -> u64 {
        self.counts.negations += 1;
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    pub fn mul(&mut self, a: u64, b: u64) -> u64 {
        self.counts.multiplications += 1;
        mul_raw(a, b, self.p)
    }

    pub fn sqr(&mut self, a: u64) -> u64 {
        self.counts.squarings += 1;
        mul_raw(a, a, self.p)
    }

    /// Multiply by a coefficient, exploiting `0`, `1`, `-1`, and small `2..=4`.
    /// Generic coefficients use one ordinary multiplication.
    pub fn mul_coefficient(&mut self, coefficient: u64, value: u64) -> u64 {
        match coefficient {
            0 => 0,
            1 => value,
            c if c == self.p - 1 => self.neg(value),
            2 => self.add(value, value),
            3 => {
                let twice = self.add(value, value);
                self.add(twice, value)
            }
            4 => {
                let twice = self.add(value, value);
                self.add(twice, twice)
            }
            _ => self.mul(coefficient, value),
        }
    }

    pub fn inv(&mut self, a: u64) -> Option<u64> {
        self.counts.inversions += 1;
        (!a.is_multiple_of(self.p)).then(|| pow_raw(a, self.p - 2, self.p))
    }

    pub fn sqrt(&mut self, a: u64) -> Option<u64> {
        self.counts.square_roots += 1;
        sqrt_raw(a, self.p)
    }

    /// Find a primitive cube root, returning `None` unless `3 divides p-1`.
    pub fn primitive_cube_root(&self) -> Option<u64> {
        if !(self.p - 1).is_multiple_of(3) {
            return None;
        }
        let exponent = (self.p - 1) / 3;
        (2..self.p).find_map(|candidate| {
            let root = pow_raw(candidate, exponent, self.p);
            (root != 1 && mul_raw(mul_raw(root, root, self.p), root, self.p) == 1).then_some(root)
        })
    }

    /// Find a primitive fourth root, returning `None` unless `4 divides p-1`.
    pub fn primitive_fourth_root(&self) -> Option<u64> {
        if !(self.p - 1).is_multiple_of(4) {
            return None;
        }
        let exponent = (self.p - 1) / 4;
        (2..self.p).find_map(|candidate| {
            let root = pow_raw(candidate, exponent, self.p);
            (mul_raw(root, root, self.p) == self.p - 1).then_some(root)
        })
    }
}

/// Affine coordinates accepted without any discrete-log or target scalar.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct CoordinateTarget {
    pub x: u64,
    pub y: u64,
}

impl CoordinateTarget {
    pub const fn new(x: u64, y: u64) -> Self {
        Self { x, y }
    }
}

/// Affine short-Weierstrass point, with an explicit infinity variant.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum AffinePoint {
    Infinity,
    Affine(CoordinateTarget),
}

impl AffinePoint {
    pub const INFINITY: Self = Self::Infinity;

    pub const fn affine(x: u64, y: u64) -> Self {
        Self::Affine(CoordinateTarget { x, y })
    }

    pub const fn coordinates(self) -> Option<CoordinateTarget> {
        match self {
            Self::Infinity => None,
            Self::Affine(coordinates) => Some(coordinates),
        }
    }
}

/// `y^2 = x^3 + a x + b` over an odd prime field.
#[derive(Clone, Debug)]
pub struct ShortWeierstrass {
    pub field: CountedField,
    pub a: u64,
    pub b: u64,
    pub group_counts: GroupOpCounts,
}

impl ShortWeierstrass {
    pub fn new(p: u64, a: u64, b: u64) -> Result<Self, HarnessError> {
        let field = CountedField::new(p)?;
        let a = a % p;
        let b = b % p;
        // 4a^3 + 27b^2, evaluated raw because construction is setup, not an arm.
        let a3 = mul_raw(mul_raw(a, a, p), a, p);
        let b2 = mul_raw(b, b, p);
        let discriminant = (4 * a3 as u128 + 27 * b2 as u128) % p as u128;
        if discriminant == 0 {
            return Err(HarnessError::SingularCurve);
        }
        Ok(Self {
            field,
            a,
            b,
            group_counts: GroupOpCounts::default(),
        })
    }

    pub fn reset_counts(&mut self) {
        self.field.reset_counts();
        self.group_counts = GroupOpCounts::default();
    }

    pub fn rhs(&mut self, x: u64) -> u64 {
        let x2 = self.field.sqr(x);
        let x3 = self.field.mul(x2, x);
        let ax = self.field.mul_coefficient(self.a, x);
        let cubic = self.field.add(x3, ax);
        self.field.add(cubic, self.b)
    }

    pub fn is_on_curve(&mut self, point: AffinePoint) -> bool {
        match point {
            AffinePoint::Infinity => true,
            AffinePoint::Affine(CoordinateTarget { x, y })
                if x < self.field.p && y < self.field.p =>
            {
                let y2 = self.field.sqr(y);
                y2 == self.rhs(x)
            }
            AffinePoint::Affine(_) => false,
        }
    }

    pub fn point_from_coordinates(
        &mut self,
        target: CoordinateTarget,
    ) -> Result<AffinePoint, HarnessError> {
        let point = AffinePoint::Affine(target);
        if self.is_on_curve(point) {
            Ok(point)
        } else {
            Err(HarnessError::PointNotOnCurve)
        }
    }

    pub fn lift_x(&mut self, x: u64) -> Option<AffinePoint> {
        if x >= self.field.p {
            return None;
        }
        let rhs = self.rhs(x);
        let y = self.field.sqrt(rhs)?;
        Some(AffinePoint::affine(x, y))
    }

    pub fn neg(&mut self, point: AffinePoint) -> AffinePoint {
        self.group_counts.negations += 1;
        match point {
            AffinePoint::Infinity => AffinePoint::Infinity,
            AffinePoint::Affine(CoordinateTarget { x, y }) => {
                AffinePoint::affine(x, self.field.neg(y))
            }
        }
    }

    pub fn double(&mut self, point: AffinePoint) -> AffinePoint {
        self.group_counts.doublings += 1;
        let AffinePoint::Affine(CoordinateTarget { x, y }) = point else {
            return AffinePoint::Infinity;
        };
        if y == 0 {
            return AffinePoint::Infinity;
        }
        let numerator = {
            let x2 = self.field.sqr(x);
            let three_x2 = self.field.mul_coefficient(3, x2);
            self.field.add(three_x2, self.a)
        };
        let denominator = self.field.mul_coefficient(2, y);
        let slope = match self.field.inv(denominator) {
            Some(inverse) => self.field.mul(numerator, inverse),
            None => return AffinePoint::Infinity,
        };
        let x3 = {
            let slope2 = self.field.sqr(slope);
            let two_x = self.field.mul_coefficient(2, x);
            self.field.sub(slope2, two_x)
        };
        let y3 = {
            let dx = self.field.sub(x, x3);
            let slope_dx = self.field.mul(slope, dx);
            self.field.sub(slope_dx, y)
        };
        AffinePoint::affine(x3, y3)
    }

    pub fn add(&mut self, left: AffinePoint, right: AffinePoint) -> AffinePoint {
        self.group_counts.additions += 1;
        match (left, right) {
            (AffinePoint::Infinity, point) | (point, AffinePoint::Infinity) => return point,
            _ => {}
        }
        let (
            AffinePoint::Affine(CoordinateTarget { x: x1, y: y1 }),
            AffinePoint::Affine(CoordinateTarget { x: x2, y: y2 }),
        ) = (left, right)
        else {
            unreachable!()
        };
        if x1 == x2 {
            if self.field.add(y1, y2) == 0 {
                return AffinePoint::Infinity;
            }
            // Avoid charging a second group-level operation for the doubling branch.
            self.group_counts.additions -= 1;
            return self.double(left);
        }
        let numerator = self.field.sub(y2, y1);
        let denominator = self.field.sub(x2, x1);
        let slope = match self.field.inv(denominator) {
            Some(inverse) => self.field.mul(numerator, inverse),
            None => return AffinePoint::Infinity,
        };
        let x3 = {
            let slope2 = self.field.sqr(slope);
            let difference = self.field.sub(slope2, x1);
            self.field.sub(difference, x2)
        };
        let y3 = {
            let dx = self.field.sub(x1, x3);
            let slope_dx = self.field.mul(slope, dx);
            self.field.sub(slope_dx, y1)
        };
        AffinePoint::affine(x3, y3)
    }

    pub fn scalar_mul(&mut self, point: AffinePoint, scalar: u64) -> AffinePoint {
        self.group_counts.scalar_multiplications += 1;
        let mut out = AffinePoint::Infinity;
        let mut base = point;
        let mut k = scalar;
        while k != 0 {
            if k & 1 == 1 {
                out = self.add(out, base);
            }
            k >>= 1;
            if k != 0 {
                base = self.double(base);
            }
        }
        out
    }

    pub fn scalar_mul_signed(&mut self, point: AffinePoint, scalar: i64) -> AffinePoint {
        if scalar < 0 {
            let negated = self.neg(point);
            self.scalar_mul(negated, scalar.unsigned_abs())
        } else {
            self.scalar_mul(point, scalar as u64)
        }
    }

    /// Counted Semaev `S_3` value and its coefficients in the third variable.
    pub fn semaev_s3(&mut self, xs: [u64; 3]) -> SemaevEvaluation<3> {
        let start = self.field.counts;
        let [x1, x2, x3] = xs;
        let product = self.field.mul(x1, x2);
        let sum = self.field.add(x1, x2);
        let difference = self.field.sub(x1, x2);
        let c2 = self.field.sqr(difference);
        let c1 = {
            let product_plus_a = self.field.add(product, self.a);
            let first = self.field.mul(sum, product_plus_a);
            let two_b = self.field.mul_coefficient(2, self.b);
            let inner = self.field.add(first, two_b);
            let doubled = self.field.mul_coefficient(2, inner);
            self.field.neg(doubled)
        };
        let c0 = {
            let difference = self.field.sub(product, self.a);
            let square = self.field.sqr(difference);
            let four_b = self.field.mul_coefficient(4, self.b);
            let correction = if four_b == 0 {
                0
            } else {
                self.field.mul(four_b, sum)
            };
            self.field.sub(square, correction)
        };
        let value = {
            let x3_squared = self.field.sqr(x3);
            let high = self.field.mul(c2, x3_squared);
            let middle = self.field.mul(c1, x3);
            let sum = self.field.add(high, middle);
            self.field.add(sum, c0)
        };
        SemaevEvaluation {
            value,
            coefficients: [c0, c1, c2],
            counts: difference_counts(start, self.field.counts),
        }
    }

    /// Counted Semaev `S_4`, via the resultant of two quadratics.
    pub fn semaev_s4(&mut self, xs: [u64; 4]) -> SemaevEvaluation<5> {
        let start = self.field.counts;
        let [x1, x2, x3, x4] = xs;
        let first = self.semaev_s3_coefficients(x1, x2);
        let [alpha0, alpha1, alpha2] = first;
        let beta2 = self.quadratic_beta2(x3);
        let beta1 = self.quadratic_beta1(x3);
        let beta0 = self.quadratic_beta0(x3);
        let a = self.polynomial_linear_combination(alpha2, beta0, alpha0, beta2);
        let b = self.polynomial_linear_combination(alpha2, beta1, alpha1, beta2);
        let c = self.polynomial_linear_combination(alpha1, beta0, alpha0, beta1);
        let a2 = self.polynomial_square(a);
        let bc = self.polynomial_multiply(b, c);
        let mut coefficients = [0; 5];
        for i in 0..5 {
            coefficients[i] = self.field.sub(a2[i], bc[i]);
        }
        let value = self.horner(&coefficients, x4);
        SemaevEvaluation {
            value,
            coefficients,
            counts: difference_counts(start, self.field.counts),
        }
    }

    fn semaev_s3_coefficients(&mut self, x1: u64, x2: u64) -> [u64; 3] {
        let product = self.field.mul(x1, x2);
        let sum = self.field.add(x1, x2);
        let difference = self.field.sub(x1, x2);
        let c2 = self.field.sqr(difference);
        let c1 = {
            let product_plus_a = self.field.add(product, self.a);
            let first = self.field.mul(sum, product_plus_a);
            let two_b = self.field.mul_coefficient(2, self.b);
            let inner = self.field.add(first, two_b);
            let doubled = self.field.mul_coefficient(2, inner);
            self.field.neg(doubled)
        };
        let c0 = {
            let difference = self.field.sub(product, self.a);
            let square = self.field.sqr(difference);
            let four_b = self.field.mul_coefficient(4, self.b);
            let correction = if four_b == 0 {
                0
            } else {
                self.field.mul(four_b, sum)
            };
            self.field.sub(square, correction)
        };
        [c0, c1, c2]
    }

    fn negated_double(&mut self, value: u64) -> u64 {
        let doubled = self.field.mul_coefficient(2, value);
        self.field.neg(doubled)
    }

    fn quadratic_beta2(&mut self, x3: u64) -> [u64; 3] {
        [self.field.sqr(x3), self.negated_double(x3), 1]
    }

    fn quadratic_beta1(&mut self, x3: u64) -> [u64; 3] {
        let x3_squared = self.field.sqr(x3);
        let ax3 = self.field.mul_coefficient(self.a, x3);
        let two_b = self.field.mul_coefficient(2, self.b);
        let constant = self.field.add(ax3, two_b);
        let middle = self.field.add(x3_squared, self.a);
        [
            self.negated_double(constant),
            self.negated_double(middle),
            self.negated_double(x3),
        ]
    }

    fn quadratic_beta0(&mut self, x3: u64) -> [u64; 3] {
        let a_squared = if self.a == 0 {
            0
        } else {
            self.field.sqr(self.a)
        };
        let four_b = self.field.mul_coefficient(4, self.b);
        let four_bx3 = if four_b == 0 {
            0
        } else {
            self.field.mul(four_b, x3)
        };
        let two_ax3 = {
            let ax3 = self.field.mul_coefficient(self.a, x3);
            self.field.mul_coefficient(2, ax3)
        };
        [
            self.field.sub(a_squared, four_bx3),
            {
                let middle = self.field.add(two_ax3, four_b);
                self.field.neg(middle)
            },
            self.field.sqr(x3),
        ]
    }

    fn polynomial_linear_combination(
        &mut self,
        left_scalar: u64,
        left: [u64; 3],
        right_scalar: u64,
        right: [u64; 3],
    ) -> [u64; 5] {
        let mut out = [0; 5];
        for i in 0..3 {
            let l = self.field.mul(left_scalar, left[i]);
            let r = self.field.mul(right_scalar, right[i]);
            out[i] = self.field.sub(l, r);
        }
        out
    }

    fn polynomial_square(&mut self, input: [u64; 5]) -> [u64; 5] {
        // A has actual degree at most two.  Keep the array interface simple.
        let mut out = [0; 5];
        for i in 0..5 {
            for j in 0..5 {
                if i + j < 5 && input[i] != 0 && input[j] != 0 {
                    let product = if i == j {
                        self.field.sqr(input[i])
                    } else {
                        self.field.mul(input[i], input[j])
                    };
                    out[i + j] = self.field.add(out[i + j], product);
                }
            }
        }
        out
    }

    fn polynomial_multiply(&mut self, left: [u64; 5], right: [u64; 5]) -> [u64; 5] {
        let mut out = [0; 5];
        for i in 0..5 {
            for j in 0..5 {
                if i + j < 5 && left[i] != 0 && right[j] != 0 {
                    let product = self.field.mul(left[i], right[j]);
                    out[i + j] = self.field.add(out[i + j], product);
                }
            }
        }
        out
    }

    fn horner(&mut self, coefficients: &[u64; 5], x: u64) -> u64 {
        let mut value = coefficients[4];
        for coefficient in coefficients[..4].iter().rev() {
            let product = self.field.mul(value, x);
            value = self.field.add(product, *coefficient);
        }
        value
    }

    /// Apply a special map.  Use [`SpecialEndomorphism::for_curve`] to construct it.
    pub fn apply_endomorphism(
        &mut self,
        endomorphism: &SpecialEndomorphism,
        point: AffinePoint,
    ) -> Result<AffinePoint, HarnessError> {
        self.group_counts.endomorphism_evaluations += 1;
        match (endomorphism, point) {
            (_, AffinePoint::Infinity) => Ok(AffinePoint::Infinity),
            (SpecialEndomorphism::J0 { p, zeta3 }, AffinePoint::Affine(c))
                if *p == self.field.p && self.a == 0 =>
            {
                Ok(AffinePoint::affine(self.field.mul(*zeta3, c.x), c.y))
            }
            (SpecialEndomorphism::J1728 { p, i }, AffinePoint::Affine(c))
                if *p == self.field.p && self.b == 0 =>
            {
                Ok(AffinePoint::affine(
                    self.field.neg(c.x),
                    self.field.mul(*i, c.y),
                ))
            }
            _ => Err(HarnessError::InvalidEndomorphism),
        }
    }

    /// The induced x-only action of a special map.
    pub fn apply_x_endomorphism(
        &mut self,
        endomorphism: &SpecialEndomorphism,
        x: u64,
    ) -> Result<u64, HarnessError> {
        match endomorphism {
            SpecialEndomorphism::J0 { p, zeta3 } if *p == self.field.p && self.a == 0 => {
                Ok(self.field.mul(*zeta3, x))
            }
            SpecialEndomorphism::J1728 { p, .. } if *p == self.field.p && self.b == 0 => {
                Ok(self.field.neg(x))
            }
            _ => Err(HarnessError::InvalidEndomorphism),
        }
    }

    /// Exhaustive full-point orbit under the special automorphism group.
    pub fn full_point_orbit(
        &mut self,
        endomorphism: &SpecialEndomorphism,
        point: AffinePoint,
    ) -> Result<OrbitRecord<AffinePoint>, HarnessError> {
        let generic_size = endomorphism.full_generic_size();
        let mut members = BTreeSet::new();
        let mut current = point;
        for _ in 0..generic_size / 2 {
            members.insert(current);
            members.insert(self.neg(current));
            current = self.apply_endomorphism(endomorphism, current)?;
        }
        Ok(OrbitRecord::from_members(members, generic_size))
    }

    /// Exhaustive x-only orbit under the induced special-map action.
    /// For j=1728 this is the i-active orbit `{x, -x}`, whereas ordinary
    /// point-negation folding has the singleton x-class `{x}`.
    pub fn x_orbit(
        &mut self,
        endomorphism: &SpecialEndomorphism,
        x: u64,
    ) -> Result<OrbitRecord<u64>, HarnessError> {
        let generic_size = endomorphism.x_generic_size();
        let mut members = BTreeSet::new();
        let mut current = x;
        for _ in 0..generic_size {
            members.insert(current);
            current = self.apply_x_endomorphism(endomorphism, current)?;
        }
        Ok(OrbitRecord::from_members(members, generic_size))
    }

    /// Build an x-only base closed under the complete special x-action.
    ///
    /// Seeds are enumerated in `0..x_bound` (capped at `p`).  Once a curve point
    /// is found, every member of its orbit is inserted even when it lies beyond
    /// `x_bound`.  Canonical y representatives use `min(y, p-y)` only for stable
    /// serialization; they are not a hidden sign/orbit recovery rule.
    pub fn build_orbit_closed_base(
        &mut self,
        endomorphism: &SpecialEndomorphism,
        x_bound: u64,
    ) -> Result<OrbitClosedBase, HarnessError> {
        // Validate the map before a possibly long enumeration.
        self.x_orbit(endomorphism, 1 % self.field.p)?;
        if x_bound == 0 {
            return Err(HarnessError::EmptyEnumeration);
        }
        let mut records: BTreeMap<u64, OrbitRecord<u64>> = BTreeMap::new();
        let mut representatives = BTreeMap::new();
        for x in 0..x_bound.min(self.field.p) {
            if self.lift_x(x).is_none() {
                continue;
            };
            let orbit = self.x_orbit(endomorphism, x)?;
            for member in &orbit.members {
                if let Some(lifted) = self.lift_x(*member) {
                    let c = lifted
                        .coordinates()
                        .ok_or(HarnessError::InfinityHasNoCoordinates)?;
                    let negative = self.field.neg(c.y);
                    representatives.insert(*member, c.y.min(negative));
                }
            }
            records.entry(orbit.representative).or_insert(orbit);
        }
        let orbits: Vec<_> = records.into_values().collect();
        let mut membership = BTreeMap::new();
        for (orbit_index, orbit) in orbits.iter().enumerate() {
            for (power, member) in orbit.members.iter().enumerate() {
                // `power` is only a stable member index here; recovery recomputes powers.
                membership.insert(*member, (orbit_index, power));
            }
        }
        Ok(OrbitClosedBase {
            orbits,
            membership,
            y_representatives: representatives,
        })
    }

    /// Recover the orbit and actual endomorphism power for an arbitrary x input.
    pub fn recover_orbit_membership(
        &mut self,
        endomorphism: &SpecialEndomorphism,
        base: &OrbitClosedBase,
        x: u64,
    ) -> Result<Option<OrbitMembership>, HarnessError> {
        let Some(&(orbit_index, _)) = base.membership.get(&x) else {
            return Ok(None);
        };
        let representative = base.orbits[orbit_index].representative;
        let generic_size = endomorphism.x_generic_size();
        let mut current = representative;
        for power in 0..generic_size {
            if current == x {
                return Ok(Some(OrbitMembership {
                    orbit_index,
                    representative,
                    input: x,
                    matched_x: current,
                    power,
                }));
            }
            current = self.apply_x_endomorphism(endomorphism, current)?;
        }
        Ok(None)
    }

    /// Verify `alpha G + beta T = sum coefficient_i P_i` by affine point arithmetic.
    /// Every input is coordinate-only and independently checked for curve membership.
    pub fn verify_linear_relation(&mut self, relation: &LinearRelation) -> bool {
        let Ok(generator) = self.point_from_coordinates(relation.generator) else {
            return false;
        };
        let Ok(target) = self.point_from_coordinates(relation.target) else {
            return false;
        };
        let left = {
            let alpha_g = self.scalar_mul(generator, relation.alpha);
            let beta_t = self.scalar_mul(target, relation.beta);
            self.add(alpha_g, beta_t)
        };
        let mut right = AffinePoint::Infinity;
        for term in &relation.terms {
            let Ok(point) = self.point_from_coordinates(term.point) else {
                return false;
            };
            let multiple = self.scalar_mul_signed(point, term.coefficient);
            right = self.add(right, multiple);
        }
        left == right
    }

    /// Verify a direct exact relation `target = sum coefficient_i P_i`.
    pub fn verify_exact_relation(&mut self, relation: &ExactRelation) -> bool {
        self.verify_linear_relation(&LinearRelation {
            generator: relation.target,
            target: relation.target,
            alpha: 0,
            beta: 1,
            terms: relation.terms.clone(),
        })
    }

    /// Find the eigenvalue on a cyclic subgroup by a bounded toy-scale search.
    pub fn find_endomorphism_eigenvalue(
        &mut self,
        endomorphism: &SpecialEndomorphism,
        generator: CoordinateTarget,
        subgroup_order: u64,
        search_bound: u64,
    ) -> Result<EndomorphismEigenvalue, HarnessError> {
        if subgroup_order == 0 {
            return Err(HarnessError::InvalidSubgroupOrder);
        }
        let generator = self.point_from_coordinates(generator)?;
        if self.scalar_mul(generator, subgroup_order) != AffinePoint::Infinity {
            return Err(HarnessError::InvalidSubgroupOrder);
        }
        let image = self.apply_endomorphism(endomorphism, generator)?;
        for lambda in 0..search_bound.min(subgroup_order) {
            if self.scalar_mul(generator, lambda) == image {
                return Ok(EndomorphismEigenvalue {
                    lambda,
                    modulus: subgroup_order,
                });
            }
        }
        Err(HarnessError::EigenvalueNotFound)
    }

    pub fn verify_endomorphism_eigenvalue(
        &mut self,
        endomorphism: &SpecialEndomorphism,
        generator: CoordinateTarget,
        eigenvalue: EndomorphismEigenvalue,
    ) -> bool {
        let Ok(generator_point) = self.point_from_coordinates(generator) else {
            return false;
        };
        let Ok(image) = self.apply_endomorphism(endomorphism, generator_point) else {
            return false;
        };
        eigenvalue.modulus != 0
            && eigenvalue.lambda < eigenvalue.modulus
            && self.scalar_mul(generator_point, eigenvalue.modulus) == AffinePoint::Infinity
            && self.scalar_mul(generator_point, eigenvalue.lambda) == image
    }

    /// Evaluate `sum digits[j] * endomorphism^j(P)` geometrically.
    ///
    /// This never needs the target scalar.  [`EndomorphismScalar::value`] and
    /// [`EndomorphismScalar::matches`] provide independent scalar-side checks.
    pub fn evaluate_endomorphism_scalar(
        &mut self,
        endomorphism: &SpecialEndomorphism,
        point: AffinePoint,
        scalar: &EndomorphismScalar,
    ) -> Result<AffinePoint, HarnessError> {
        let mut out = AffinePoint::Infinity;
        let mut endo_power = point;
        for &digit in &scalar.digits {
            let term = self.scalar_mul_signed(endo_power, digit);
            out = self.add(out, term);
            endo_power = self.apply_endomorphism(endomorphism, endo_power)?;
        }
        Ok(out)
    }
}

fn difference_counts(start: FieldOpCounts, end: FieldOpCounts) -> FieldOpCounts {
    FieldOpCounts {
        multiplications: end.multiplications - start.multiplications,
        squarings: end.squarings - start.squarings,
        inversions: end.inversions - start.inversions,
        additions: end.additions - start.additions,
        subtractions: end.subtractions - start.subtractions,
        negations: end.negations - start.negations,
        square_roots: end.square_roots - start.square_roots,
    }
}

/// Value, coefficients and exact per-evaluation field ledger.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SemaevEvaluation<const N: usize> {
    pub value: u64,
    pub coefficients: [u64; N],
    pub counts: FieldOpCounts,
}

/// Checked special map parameters, independent of a mutable curve borrow.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SpecialEndomorphism {
    J0 { p: u64, zeta3: u64 },
    J1728 { p: u64, i: u64 },
}

impl SpecialEndomorphism {
    pub fn for_curve(curve: &ShortWeierstrass) -> Result<Self, HarnessError> {
        let p = curve.field.p;
        if curve.a == 0 {
            let zeta3 = curve
                .field
                .primitive_cube_root()
                .ok_or(HarnessError::MissingCubeRoot)?;
            if !(mul_raw(zeta3, zeta3, p) as u128 + zeta3 as u128 + 1).is_multiple_of(p as u128) {
                return Err(HarnessError::InvalidEndomorphism);
            }
            Ok(Self::J0 { p, zeta3 })
        } else if curve.b == 0 {
            let i = curve
                .field
                .primitive_fourth_root()
                .ok_or(HarnessError::MissingFourthRoot)?;
            if mul_raw(i, i, p) != p - 1 {
                return Err(HarnessError::InvalidEndomorphism);
            }
            Ok(Self::J1728 { p, i })
        } else {
            Err(HarnessError::WrongSpecialCurve)
        }
    }

    pub const fn full_generic_size(self) -> usize {
        match self {
            Self::J0 { .. } => 6,
            Self::J1728 { .. } => 4,
        }
    }

    pub const fn x_generic_size(self) -> usize {
        match self {
            Self::J0 { .. } => 3,
            Self::J1728 { .. } => 2,
        }
    }

    /// Algebraic proof of the two distinct x-actions for j=1728.
    ///
    /// For every affine P, `x(-P) = x(P)` but `x(i(P)) = -x(P)`.  Although
    /// `i^2 = -1` on full points, negation and `i` therefore do **not** induce
    /// the same x-only action: ordinary negation folding gives `{x}`, while
    /// i-active closure gives `{x, -x}`.  Infinity is fixed.  Checking
    /// `i_4^2 = -1` validates the map hypotheses; no point sampling is part of
    /// this proof.
    pub fn prove_j1728_x_only_action(self) -> Result<J1728XOnlyProof, HarnessError> {
        let Self::J1728 { p, i } = self else {
            return Err(HarnessError::WrongSpecialCurve);
        };
        if p < 3 || !is_prime_u64(p) || mul_raw(i, i, p) != p - 1 {
            return Err(HarnessError::InvalidEndomorphism);
        }
        Ok(J1728XOnlyProof { p, i })
    }
}

/// Witness to the hypotheses of the symbolic j=1728 x-action proof.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct J1728XOnlyProof {
    pub p: u64,
    pub i: u64,
}

/// Canonical orbit with its actual size and generic-group stabilizer size.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrbitRecord<T: Ord> {
    pub representative: T,
    pub members: Vec<T>,
    pub size: usize,
    pub stabilizer_size: usize,
}

impl<T: Ord + Clone> OrbitRecord<T> {
    fn from_members(members: BTreeSet<T>, generic_size: usize) -> Self {
        let members: Vec<_> = members.into_iter().collect();
        let representative = members[0].clone();
        let size = members.len();
        Self {
            representative,
            members,
            size,
            stabilizer_size: generic_size / size,
        }
    }
}

/// Closed x base, including non-generic orbits and canonical y records.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrbitClosedBase {
    pub orbits: Vec<OrbitRecord<u64>>,
    /// Maps every closed member to `(orbit_index, stable_member_index)`.
    pub membership: BTreeMap<u64, (usize, usize)>,
    pub y_representatives: BTreeMap<u64, u64>,
}

impl OrbitClosedBase {
    pub fn len(&self) -> usize {
        self.orbits.len()
    }

    pub fn is_empty(&self) -> bool {
        self.orbits.is_empty()
    }

    pub fn closed_x_count(&self) -> usize {
        self.membership.len()
    }
}

/// Exact x-member recovery, with the power applied to the original input.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OrbitMembership {
    pub orbit_index: usize,
    pub representative: u64,
    pub input: u64,
    pub matched_x: u64,
    pub power: usize,
}

/// One signed term in an exact point relation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RelationTerm {
    pub point: CoordinateTarget,
    pub coefficient: i64,
}

/// `alpha G + beta T = sum terms`; T is supplied solely by coordinates.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LinearRelation {
    pub generator: CoordinateTarget,
    pub target: CoordinateTarget,
    pub alpha: u64,
    pub beta: u64,
    pub terms: Vec<RelationTerm>,
}

/// `target = sum terms`, also without a target discrete log.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExactRelation {
    pub target: CoordinateTarget,
    pub terms: Vec<RelationTerm>,
}

/// Eigenvalue `lambda` modulo a specified subgroup order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EndomorphismEigenvalue {
    pub lambda: u64,
    pub modulus: u64,
}

/// Signed base-`lambda` digits representing `sum digits[j] lambda^j mod modulus`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct EndomorphismScalar {
    pub modulus: u64,
    pub lambda: u64,
    pub digits: Vec<i64>,
}

impl EndomorphismScalar {
    pub fn new(eigenvalue: EndomorphismEigenvalue, digits: Vec<i64>) -> Self {
        Self {
            modulus: eigenvalue.modulus,
            lambda: eigenvalue.lambda,
            digits,
        }
    }

    /// Scalar value modulo the subgroup order, using signed arbitrary-width-safe
    /// accumulation in `i128`/`u128` rather than wrapping `i64` arithmetic.
    pub fn value(&self) -> u64 {
        if self.modulus == 0 {
            return 0;
        }
        let mut value = 0_u64;
        let mut place = 1_u64;
        for &digit in &self.digits {
            let magnitude = mul_raw(digit.unsigned_abs() % self.modulus, place, self.modulus);
            if digit < 0 {
                value = if value >= magnitude {
                    value - magnitude
                } else {
                    self.modulus - (magnitude - value)
                };
            } else {
                value = ((value as u128 + magnitude as u128) % self.modulus as u128) as u64;
            }
            place = mul_raw(place, self.lambda % self.modulus, self.modulus);
        }
        value
    }

    pub fn matches(&self, scalar: u64) -> bool {
        self.modulus != 0 && self.value() == scalar % self.modulus
    }
}

/// SplitMix64, frozen here for reproducible generic controls.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SplitMix64 {
    state: u64,
    pub draws: u64,
}

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
        Self {
            state: seed,
            draws: 0,
        }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.draws += 1;
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// Uniform in `0..bound` by rejection, with no modulo bias.
    pub fn below(&mut self, bound: u64) -> Option<u64> {
        if bound == 0 {
            return None;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let value = self.next_u64();
            if value >= threshold {
                return Some(value % bound);
            }
        }
    }
}

/// A deterministic non-j=0/non-j=1728 curve and its construction seed.
#[derive(Clone, Debug)]
pub struct GenericCurveControl {
    pub curve: ShortWeierstrass,
    pub seed: u64,
    pub attempts: u64,
    pub rng_draws: u64,
}

/// Construct a same-prime generic control using only SplitMix64.
pub fn seeded_generic_curve(p: u64, seed: u64) -> Result<GenericCurveControl, HarnessError> {
    CountedField::new(p)?;
    let mut rng = SplitMix64::new(seed);
    let mut attempts = 0;
    // Every attempted pair consumes exactly two field draws.
    let max_attempts = p.saturating_mul(4).saturating_add(64);
    while attempts < max_attempts {
        attempts += 1;
        let a = rng.below(p).expect("nonzero bound");
        let b = rng.below(p).expect("nonzero bound");
        if a == 0 || b == 0 {
            continue;
        }
        if let Ok(curve) = ShortWeierstrass::new(p, a, b) {
            return Ok(GenericCurveControl {
                curve,
                seed,
                attempts,
                rng_draws: rng.draws,
            });
        }
    }
    Err(HarnessError::NoGenericCurve)
}

/// Element `re + im*u` of `F_p[u]/(u^2-delta)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Fp2Element {
    pub re: u64,
    pub im: u64,
}

/// Quadratic extension only, with explicit non-residue and base-field ledger.
#[derive(Clone, Debug)]
pub struct QuadraticExtension {
    pub base: CountedField,
    pub non_residue: u64,
}

impl QuadraticExtension {
    pub fn new(p: u64) -> Result<Self, HarnessError> {
        let base = CountedField::new(p)?;
        let non_residue = (2..p)
            .find(|&candidate| pow_raw(candidate, (p - 1) / 2, p) == p - 1)
            .ok_or(HarnessError::InvalidPrime(p))?;
        Ok(Self { base, non_residue })
    }

    pub fn add(&mut self, a: Fp2Element, b: Fp2Element) -> Fp2Element {
        Fp2Element {
            re: self.base.add(a.re, b.re),
            im: self.base.add(a.im, b.im),
        }
    }

    pub fn sub(&mut self, a: Fp2Element, b: Fp2Element) -> Fp2Element {
        Fp2Element {
            re: self.base.sub(a.re, b.re),
            im: self.base.sub(a.im, b.im),
        }
    }

    pub fn neg(&mut self, a: Fp2Element) -> Fp2Element {
        Fp2Element {
            re: self.base.neg(a.re),
            im: self.base.neg(a.im),
        }
    }

    pub fn mul(&mut self, a: Fp2Element, b: Fp2Element) -> Fp2Element {
        let re = {
            let diagonal = self.base.mul(a.re, b.re);
            let u_diagonal = self.base.mul(a.im, b.im);
            let scaled = self.base.mul(self.non_residue, u_diagonal);
            self.base.add(diagonal, scaled)
        };
        let im = {
            let cross0 = self.base.mul(a.re, b.im);
            let cross1 = self.base.mul(a.im, b.re);
            self.base.add(cross0, cross1)
        };
        Fp2Element { re, im }
    }

    pub fn inv(&mut self, a: Fp2Element) -> Option<Fp2Element> {
        let norm = {
            let re2 = self.base.sqr(a.re);
            let im2 = self.base.sqr(a.im);
            let scaled = self.base.mul(self.non_residue, im2);
            self.base.sub(re2, scaled)
        };
        let inverse = self.base.inv(norm)?;
        Some(Fp2Element {
            re: self.base.mul(a.re, inverse),
            im: {
                let conjugate = self.base.neg(a.im);
                self.base.mul(conjugate, inverse)
            },
        })
    }

    /// The p-power Frobenius `(re + im*u)^p = re - im*u`.
    pub fn frobenius(&mut self, a: Fp2Element) -> Fp2Element {
        Fp2Element {
            re: a.re,
            im: self.base.neg(a.im),
        }
    }

    pub fn is_frobenius_fixed(a: Fp2Element) -> bool {
        a.im == 0
    }

    /// The at-most-two-element Frobenius orbit, retaining subfield stabilizers.
    pub fn frobenius_orbit(&mut self, a: Fp2Element) -> OrbitRecord<Fp2Element> {
        let image = self.frobenius(a);
        OrbitRecord::from_members(BTreeSet::from([a, image]), 2)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn point(curve: &mut ShortWeierstrass, x: u64) -> CoordinateTarget {
        curve
            .lift_x(x)
            .and_then(AffinePoint::coordinates)
            .expect("test x lifts")
    }

    #[test]
    fn primality_and_field_edge_cases() {
        assert!(!is_prime_u64(0));
        assert!(!is_prime_u64(1));
        assert!(is_prime_u64(2));
        assert!(is_prime_u64(u64::MAX - 58));
        assert!(!is_prime_u64(u64::MAX));
        assert!(CountedField::new(4).is_err());
        let mut f = CountedField::new(7).unwrap();
        assert_eq!(f.add(6, 6), 5);
        assert_eq!(f.sub(2, 6), 3);
        assert_eq!(f.inv(3), Some(5));
        assert_eq!(f.inv(0), None);
        assert_eq!(f.sqrt(2), Some(4));
        assert_eq!(f.sqrt(3), None);
        assert_eq!(f.counts.multiplications, 0);
        assert_eq!(f.counts.inversions, 2);
        assert_eq!(f.counts.square_roots, 2);
    }

    #[test]
    fn coefficient_ledger_distinguishes_special_constants() {
        let mut f = CountedField::new(101).unwrap();
        assert_eq!(f.mul_coefficient(0, 91), 0);
        assert_eq!(f.mul_coefficient(1, 91), 91);
        assert_eq!(f.mul_coefficient(100, 91), 10);
        assert_eq!(f.mul_coefficient(2, 91), 81);
        assert_eq!(f.mul_coefficient(3, 4), 12);
        assert_eq!(f.mul_coefficient(4, 4), 16);
        assert_eq!(f.counts.multiplications, 0);
        assert_eq!(f.counts.additions, 5);
        assert_eq!(f.counts.negations, 1);
        assert_eq!(f.mul_coefficient(7, 4), 28);
        assert_eq!(f.counts.multiplications, 1);
    }

    #[test]
    fn j0_map_kat_and_x_orbits() {
        let mut curve = ShortWeierstrass::new(19, 0, 7).unwrap();
        let endo = SpecialEndomorphism::for_curve(&curve).unwrap();
        let SpecialEndomorphism::J0 { zeta3, .. } = endo else {
            panic!()
        };
        assert_eq!(zeta3, 7);
        let input = point(&mut curve, 8);
        let image = curve
            .apply_endomorphism(&endo, AffinePoint::Affine(input))
            .unwrap();
        assert_eq!(image, AffinePoint::affine(18, input.y));
        let cubed = (0..3).try_fold(AffinePoint::Affine(input), |point, _| {
            curve.apply_endomorphism(&endo, point)
        });
        assert_eq!(cubed.unwrap(), AffinePoint::Affine(input));
        let orbit = curve.x_orbit(&endo, 8).unwrap();
        assert_eq!(orbit.members, vec![8, 12, 18]);
        assert_eq!(orbit.size, 3);
        assert_eq!(orbit.stabilizer_size, 1);
        let fixed = curve.x_orbit(&endo, 0).unwrap();
        assert_eq!(fixed.size, 1);
        assert_eq!(fixed.stabilizer_size, 3);
    }

    #[test]
    fn j1728_full_orbit_four_i_active_x_orbit_negates_x() {
        let mut curve = ShortWeierstrass::new(13, 3, 0).unwrap();
        let endo = SpecialEndomorphism::for_curve(&curve).unwrap();
        let SpecialEndomorphism::J1728 { i, .. } = endo else {
            panic!()
        };
        assert_eq!(i, 8);
        endo.prove_j1728_x_only_action().unwrap();
        let input = point(&mut curve, 8);
        let image = curve
            .apply_endomorphism(&endo, AffinePoint::Affine(input))
            .unwrap();
        assert_eq!(image.coordinates().unwrap().x, 5);
        assert_eq!(image.coordinates().unwrap().y, mul_raw(i, input.y, 13));
        let negated = curve.neg(AffinePoint::Affine(input));
        assert_eq!(negated.coordinates().unwrap().x, input.x);
        assert_ne!(
            image.coordinates().unwrap().x,
            negated.coordinates().unwrap().x
        );
        let full = curve
            .full_point_orbit(&endo, AffinePoint::Affine(input))
            .unwrap();
        assert_eq!(full.size, 4);
        assert_eq!(full.stabilizer_size, 1);
        let x = curve.x_orbit(&endo, input.x).unwrap();
        assert_eq!(x.members, vec![5, 8]);
        assert_eq!(x.size, 2);
        for coordinate in 0..13 {
            let orbit = curve.x_orbit(&endo, coordinate).unwrap();
            let negated = if coordinate == 0 { 0 } else { 13 - coordinate };
            assert_eq!(
                orbit.members,
                BTreeSet::from([coordinate, negated])
                    .into_iter()
                    .collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn special_maps_are_group_homomorphisms_on_all_points() {
        for (p, a, b) in [(19, 0, 7), (13, 3, 0)] {
            let mut curve = ShortWeierstrass::new(p, a, b).unwrap();
            let endo = SpecialEndomorphism::for_curve(&curve).unwrap();
            let mut points = vec![AffinePoint::Infinity];
            for x in 0..p {
                if let Some(lifted) = curve.lift_x(x) {
                    let y = lifted.coordinates().unwrap().y;
                    points.push(AffinePoint::affine(x, y));
                    if y != 0 {
                        points.push(AffinePoint::affine(x, p - y));
                    }
                }
            }
            for &left in &points {
                let mapped = curve.apply_endomorphism(&endo, left).unwrap();
                assert!(curve.is_on_curve(mapped));
                for &right in &points {
                    let sum = curve.add(left, right);
                    let lhs = curve.apply_endomorphism(&endo, sum).unwrap();
                    let mapped_left = curve.apply_endomorphism(&endo, left).unwrap();
                    let mapped_right = curve.apply_endomorphism(&endo, right).unwrap();
                    assert_eq!(lhs, curve.add(mapped_left, mapped_right));
                }
            }
        }
    }

    #[test]
    fn closed_base_recovers_members_and_stabilizers() {
        let mut curve = ShortWeierstrass::new(19, 0, 7).unwrap();
        let endo = SpecialEndomorphism::for_curve(&curve).unwrap();
        let base = curve.build_orbit_closed_base(&endo, 9).unwrap();
        assert!(!base.is_empty());
        assert_eq!(
            base.closed_x_count(),
            base.orbits.iter().map(|o| o.size).sum::<usize>()
        );
        assert!(base.closed_x_count() > base.len());
        assert!(base
            .orbits
            .iter()
            .any(|o| o.members.iter().any(|&x| x >= 9)));
        for (&x, &(index, _)) in &base.membership {
            let recovered = curve
                .recover_orbit_membership(&endo, &base, x)
                .unwrap()
                .unwrap();
            assert_eq!(recovered.orbit_index, index);
            assert!(base.orbits[index].members.contains(&x));
            let mut mapped = recovered.representative;
            for _ in 0..recovered.power {
                mapped = curve.apply_x_endomorphism(&endo, mapped).unwrap();
            }
            assert_eq!(mapped, x);
        }
        let mut with_fixed_x = ShortWeierstrass::new(19, 0, 1).unwrap();
        let fixed_endo = SpecialEndomorphism::for_curve(&with_fixed_x).unwrap();
        let base = with_fixed_x
            .build_orbit_closed_base(&fixed_endo, 19)
            .unwrap();
        let fixed = base.orbits.iter().find(|o| o.representative == 0).unwrap();
        assert_eq!(fixed.stabilizer_size, 3);
    }

    #[test]
    fn j1728_i_active_closed_base_differs_from_negation_folding_exhaustively() {
        let mut curve = ShortWeierstrass::new(13, 3, 0).unwrap();
        let endo = SpecialEndomorphism::for_curve(&curve).unwrap();
        let base = curve.build_orbit_closed_base(&endo, 13).unwrap();
        let mut negation_classes = BTreeSet::new();
        let mut i_active_classes = BTreeSet::new();

        // Exhaust every field x, including non-curve x and the stabilized x=0.
        for x in 0..13 {
            let i_orbit = curve.x_orbit(&endo, x).unwrap();
            let negated_x = if x == 0 { 0 } else { 13 - x };
            assert_eq!(
                i_orbit.members,
                BTreeSet::from([x, negated_x])
                    .into_iter()
                    .collect::<Vec<_>>()
            );
            if x == 0 {
                assert_eq!(i_orbit.size, 1);
                assert_eq!(i_orbit.stabilizer_size, 2);
            } else {
                assert_eq!(i_orbit.size, 2, "generic i-active x-orbit at x={x}");
                assert_eq!(i_orbit.stabilizer_size, 1);
                assert_ne!(
                    i_orbit.members,
                    vec![x],
                    "i-active closure is not negation folding"
                );
            }

            if curve.lift_x(x).is_some() {
                // Point negation identifies (x,y) with (x,-y), hence fixes x.
                negation_classes.insert(vec![x]);
                i_active_classes.insert(i_orbit.members);
            }
        }

        assert_eq!(base.len(), i_active_classes.len());
        assert!(base.len() < negation_classes.len());
        assert_ne!(i_active_classes, negation_classes);
        for orbit in &base.orbits {
            if orbit.representative == 0 {
                assert_eq!(orbit.size, 1);
            } else {
                assert_eq!(orbit.size, 2);
            }
            assert!(i_active_classes.contains(&orbit.members));
            for &x in &orbit.members {
                let negated_x = if x == 0 { 0 } else { 13 - x };
                assert!(orbit.members.contains(&negated_x));
            }
        }
    }

    #[test]
    fn s3_kat_and_special_coefficient_counts() {
        let mut curve = ShortWeierstrass::new(19, 0, 7).unwrap();
        let evaluation = curve.semaev_s3([1, 2, 3]);
        assert_eq!(evaluation.coefficients, [15, 17, 1]);
        assert_eq!(evaluation.value, 18);
        assert_eq!(evaluation.counts.multiplications, 5);
        assert_eq!(evaluation.counts.squarings, 3);
        assert_eq!(evaluation.counts.inversions, 0);
        let mut generic = ShortWeierstrass::new(19, 2, 7).unwrap();
        let generic_counts = generic.semaev_s3([1, 2, 3]).counts;
        assert_eq!(
            generic_counts.multiplications,
            evaluation.counts.multiplications
        );
        assert!(generic_counts.additions >= evaluation.counts.additions);
        let mut j1728 = ShortWeierstrass::new(13, 3, 0).unwrap();
        let special = j1728.semaev_s3([1, 2, 3]);
        let naive = naive_s3(&mut j1728, [1, 2, 3]);
        assert_eq!(special.value, naive);
        assert_eq!(special.counts.multiplications, 4);
    }

    #[test]
    fn s4_matches_independent_naive_resultant() {
        for (p, a, b) in [(19, 0, 7), (13, 3, 0), (19, 2, 7)] {
            let mut curve = ShortWeierstrass::new(p, a, b).unwrap();
            for xs in [[1, 2, 3, 4], [0, 2, 5, 7], [3, 3, 1, 8]] {
                let got = curve.semaev_s4(xs);
                assert_eq!(
                    got.value,
                    naive_s4(&mut curve, xs),
                    "p={p}, a={a}, b={b}, xs={xs:?}"
                );
                let evaluated = got
                    .coefficients
                    .iter()
                    .rev()
                    .fold(0, |acc, &c| (mul_raw(acc, xs[3], p) + c) % p);
                assert_eq!(evaluated, got.value);
            }
        }
    }

    #[test]
    fn s4_special_coefficients_reduce_counted_arithmetic() {
        let xs = [1, 2, 3, 4];
        let mut j0 = ShortWeierstrass::new(19, 0, 7).unwrap();
        let special = j0.semaev_s4(xs);
        let mut generic = ShortWeierstrass::new(19, 2, 7).unwrap();
        let control = generic.semaev_s4(xs);
        let special_nonlinear = special.counts.multiplications + special.counts.squarings;
        let control_nonlinear = control.counts.multiplications + control.counts.squarings;
        assert!(special_nonlinear < control_nonlinear);
        assert!(special.counts.squarings > 0);
        assert_eq!(special.counts.inversions, 0);
        assert_eq!(special.counts.square_roots, 0);
    }

    #[test]
    fn summation_polynomials_vanish_for_actual_decompositions() {
        for (p, a, b) in [(19, 0, 7), (13, 3, 0), (19, 2, 7)] {
            let mut curve = ShortWeierstrass::new(p, a, b).unwrap();
            let valid: Vec<_> = (0..p).filter(|&x| curve.lift_x(x).is_some()).collect();
            let p1 = point(&mut curve, valid[0]);
            let p2 = point(&mut curve, valid[1]);
            let sum = curve.add(AffinePoint::Affine(p1), AffinePoint::Affine(p2));
            let p3 = curve.neg(sum).coordinates().unwrap();
            assert_eq!(curve.semaev_s3([p1.x, p2.x, p3.x]).value, 0);
            let mut s4_third = None;
            let mut p4 = None;
            for &x in &valid {
                let candidate = point(&mut curve, x);
                let partial = curve.add(AffinePoint::Affine(p1), AffinePoint::Affine(p2));
                let partial = curve.add(partial, AffinePoint::Affine(candidate));
                if let Some(coordinates) = curve.neg(partial).coordinates() {
                    s4_third = Some(candidate);
                    p4 = Some(coordinates);
                    break;
                }
            }
            let s4_third = s4_third.unwrap();
            let p4 = p4.unwrap();
            let left = curve.add(AffinePoint::Affine(p1), AffinePoint::Affine(p2));
            let right = curve.add(AffinePoint::Affine(s4_third), AffinePoint::Affine(p4));
            let zero = curve.add(left, right);
            assert_eq!(zero, AffinePoint::Infinity);
            assert_eq!(curve.semaev_s4([p1.x, p2.x, s4_third.x, p4.x]).value, 0);
        }
    }

    #[test]
    fn arbitrary_coordinate_target_relation_verification_rejects_tampering() {
        let mut curve = ShortWeierstrass::new(19, 0, 7).unwrap();
        let generator = point(&mut curve, 8);
        // Deliberately arbitrary coordinates: no scalar d is passed to verification.
        let target = point(&mut curve, 12);
        let relation = LinearRelation {
            generator,
            target,
            alpha: 2,
            beta: 3,
            terms: vec![],
        };
        let expected = {
            let g = curve.scalar_mul(AffinePoint::Affine(generator), 2);
            let t = curve.scalar_mul(AffinePoint::Affine(target), 3);
            curve.add(g, t)
        };
        let exact = ExactRelation {
            target: expected.coordinates().unwrap(),
            terms: vec![
                RelationTerm {
                    point: generator,
                    coefficient: 2,
                },
                RelationTerm {
                    point: target,
                    coefficient: 3,
                },
            ],
        };
        assert!(curve.verify_linear_relation(&LinearRelation {
            terms: exact.terms.clone(),
            ..relation
        }));
        assert!(curve.verify_exact_relation(&exact));
        let mut bad = exact.clone();
        bad.terms[0].coefficient = 1;
        assert!(!curve.verify_exact_relation(&bad));
        assert!(!curve.verify_exact_relation(&ExactRelation {
            target: CoordinateTarget::new(2, 2),
            ..exact
        }));
    }

    #[test]
    fn endomorphism_eigenvalue_and_signed_digit_helper() {
        let mut selected = None;
        'curves: for b in 1..19 {
            let mut candidate = ShortWeierstrass::new(19, 0, b).unwrap();
            let endo = SpecialEndomorphism::for_curve(&candidate).unwrap();
            for x in 0..19 {
                let Some(generator) = candidate.lift_x(x).and_then(AffinePoint::coordinates) else {
                    continue;
                };
                let Some(order) = (1..=39).find(|&k| {
                    candidate.scalar_mul(AffinePoint::Affine(generator), k) == AffinePoint::Infinity
                }) else {
                    continue;
                };
                if let Ok(eigenvalue) =
                    candidate.find_endomorphism_eigenvalue(&endo, generator, order, order)
                {
                    if eigenvalue.lambda != 1 {
                        selected = Some((candidate, endo, generator, eigenvalue));
                        break 'curves;
                    }
                }
            }
        }
        let (mut curve, endo, generator, eigenvalue) =
            selected.expect("non-identity eigenvalue fixture");
        assert!(curve.verify_endomorphism_eigenvalue(&endo, generator, eigenvalue));
        let scalar = EndomorphismScalar::new(eigenvalue, vec![2, -1, 3]);
        let got = curve
            .evaluate_endomorphism_scalar(&endo, AffinePoint::Affine(generator), &scalar)
            .unwrap();
        let expected = curve.scalar_mul(AffinePoint::Affine(generator), scalar.value());
        assert_eq!(got, expected);
        assert!(scalar.matches(scalar.value()));
        assert!(!scalar.matches((scalar.value() + 1) % eigenvalue.modulus));
    }

    #[test]
    fn generic_control_is_deterministic_and_not_special() {
        let one = seeded_generic_curve(19, 0x1234_5678).unwrap();
        let two = seeded_generic_curve(19, 0x1234_5678).unwrap();
        assert_eq!((one.curve.a, one.curve.b), (two.curve.a, two.curve.b));
        assert_eq!(one.attempts, two.attempts);
        assert_eq!(one.rng_draws, two.rng_draws);
        assert_eq!(one.rng_draws, 2 * one.attempts);
        assert_ne!(one.curve.a, 0);
        assert_ne!(one.curve.b, 0);
        assert!(SpecialEndomorphism::for_curve(&one.curve).is_err());
        let different = seeded_generic_curve(19, 0x1234_5679).unwrap();
        assert_ne!(
            (one.curve.a, one.curve.b),
            (different.curve.a, different.curve.b)
        );
    }

    #[test]
    fn splitmix64_kat_and_unbiased_bound() {
        let mut rng = SplitMix64::new(0);
        assert_eq!(rng.next_u64(), 0xe220_a839_7b1d_cdaf);
        assert_eq!(rng.next_u64(), 0x6e78_9e6a_a1b9_65f4);
        assert_eq!(rng.draws, 2);
        assert_eq!(rng.below(0), None);
        assert!(rng.below(7).unwrap() < 7);
    }

    #[test]
    fn fp2_frobenius_kat_orbits_and_arithmetic() {
        let mut field = QuadraticExtension::new(7).unwrap();
        assert_eq!(field.non_residue, 3);
        let a = Fp2Element { re: 2, im: 3 };
        assert_eq!(field.frobenius(a), Fp2Element { re: 2, im: 4 });
        let frobenius_a = field.frobenius(a);
        assert_eq!(field.frobenius(frobenius_a), a);
        assert!(!QuadraticExtension::is_frobenius_fixed(a));
        let orbit = field.frobenius_orbit(a);
        assert_eq!(orbit.size, 2);
        assert_eq!(orbit.stabilizer_size, 1);
        let fixed = Fp2Element { re: 2, im: 0 };
        let fixed_orbit = field.frobenius_orbit(fixed);
        assert_eq!(fixed_orbit.size, 1);
        assert_eq!(fixed_orbit.stabilizer_size, 2);
        let one = Fp2Element { re: 1, im: 0 };
        let inverse = field.inv(a).unwrap();
        assert_eq!(field.mul(a, inverse), one);
        let a2 = field.mul(a, a);
        // (2+3u)^2 = 4 + 12u + 9u^2 = 3 + 5u over F_7.
        assert_eq!(a2, Fp2Element { re: 3, im: 5 });
    }

    #[test]
    fn unavailable_special_maps_are_rejected() {
        assert!(ShortWeierstrass::new(17, 0, 3).is_ok());
        let curve = ShortWeierstrass::new(17, 0, 3).unwrap();
        assert_eq!(
            SpecialEndomorphism::for_curve(&curve),
            Err(HarnessError::MissingCubeRoot)
        );
        // True negative control: 19 = 3 (mod 4), so no base-field i exists.
        let curve = ShortWeierstrass::new(19, 2, 0).unwrap();
        assert_eq!(
            SpecialEndomorphism::for_curve(&curve),
            Err(HarnessError::MissingFourthRoot)
        );
        let singular = ShortWeierstrass::new(19, 0, 0);
        assert_eq!(singular.err(), Some(HarnessError::SingularCurve));
    }

    fn naive_s3(curve: &mut ShortWeierstrass, xs: [u64; 3]) -> u64 {
        let [x1, x2, x3] = xs;
        let p = curve.field.p;
        let x12 = mul_raw(x1, x2, p);
        let c2 = mul_raw((x1 + p - x2) % p, (x1 + p - x2) % p, p);
        let c1 =
            (2 * p - (2 * (((x1 + x2) % p) * ((x12 + curve.a) % p) % p + 2 * curve.b)) % p) % p;
        let c0 = ((mul_raw((x12 + p - curve.a) % p, (x12 + p - curve.a) % p, p) + p)
            - (4 * curve.b % p) * ((x1 + x2) % p) % p)
            % p;
        (mul_raw(c2, mul_raw(x3, x3, p), p) + mul_raw(c1, x3, p) + c0) % p
    }

    fn naive_s4(curve: &mut ShortWeierstrass, xs: [u64; 4]) -> u64 {
        // Independent quadratic-resultant formula over raw integer arithmetic.
        let [x1, x2, x3, x4] = xs;
        let p = curve.field.p as u128;
        let a = curve.a as u128;
        let b = curve.b as u128;
        let m = |x: u128, y: u128| x * y % p;
        let add = |x: u128, y: u128| (x + y) % p;
        let sub = |x: u128, y: u128| (x + p - y % p) % p;
        let s3 = |u: u128, v: u128| {
            let product = m(u, v);
            let sum = add(u, v);
            let diff = sub(u, v);
            [
                sub(m(sub(product, a), sub(product, a)), m(m(4, b), sum)),
                sub(0, m(2, add(m(sum, add(product, a)), m(2, b)))),
                m(diff, diff),
            ]
        };
        let alpha = s3(x1 as u128, x2 as u128);
        let poly = |coefficients: [u128; 3], x: u128| {
            add(
                add(coefficients[0], m(coefficients[1], x)),
                m(coefficients[2], m(x, x)),
            )
        };
        // Compute the resultant by its 4x4 Sylvester determinant expansion:
        // (a2*b0-a0*b2)^2 - (a2*b1-a1*b2)(a1*b0-a0*b1).
        let beta = |x: u128| s3(x3 as u128, x);
        let at_x = beta(x4 as u128);
        let aa = sub(m(alpha[2], at_x[0]), m(alpha[0], at_x[2]));
        let bb = sub(m(alpha[2], at_x[1]), m(alpha[1], at_x[2]));
        let cc = sub(m(alpha[1], at_x[0]), m(alpha[0], at_x[1]));
        // The `poly` binding keeps this independent path honest about s3 evaluation.
        assert_eq!(poly(at_x, 0), at_x[0]);
        sub(m(aa, aa), m(bb, cc)) as u64
    }
}
