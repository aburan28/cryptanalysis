//! Small, explicit short-Weierstrass experiments over arbitrary `u64` prime fields.
//!
//! This is a correctness harness, not a constant-time or production ECC type.  In
//! particular, points are affine and scalar multiplication is ordinary double-and-add.
//! Every field operation performed by [`Fp`] is counted, including the operations used
//! to implement inversion and square roots.  No protocol, curve instance, target, or
//! random seed is fixed by this module.
//!
//! # Counter boundary
//!
//! Counts are implementation diagnostics, not a normalized cryptanalytic cost model.
//! Curve construction, point validation, sampling, square roots, and jet derivative
//! arithmetic all charge the owning curve's counter.  A twist has a separate counter.
//! Small-constant products count as multiplications.  An inversion increments both
//! `inversions` (a tally) and the multiplications/squarings used by Fermat exponentiation,
//! so summing all fields double-counts work.  Call [`Fp::reset_counts`] to delimit a
//! measured region, and use a separate field if derivative or setup costs must be
//! separated.  No inversion/multiplication ratio or performance claim is implied.

use std::cell::Cell;
use std::error::Error;
use std::fmt;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FpOpCounts {
    pub additions: u64,
    pub subtractions: u64,
    pub multiplications: u64,
    pub squarings: u64,
    pub negations: u64,
    pub inversions: u64,
}

/// A prime field with operation accounting local to this field instance.
#[derive(Debug)]
pub struct Fp {
    modulus: u64,
    counts: Cell<FpOpCounts>,
}

impl Fp {
    pub fn new(modulus: u64) -> Result<Self, HarnessError> {
        if modulus < 3 || !is_prime(modulus) {
            return Err(HarnessError::InvalidModulus(modulus));
        }
        Ok(Self {
            modulus,
            counts: Cell::new(FpOpCounts::default()),
        })
    }

    pub fn modulus(&self) -> u64 {
        self.modulus
    }

    pub fn counts(&self) -> FpOpCounts {
        self.counts.get()
    }

    pub fn reset_counts(&self) {
        self.counts.set(FpOpCounts::default());
    }

    fn tick(&self, update: impl FnOnce(&mut FpOpCounts)) {
        let mut counts = self.counts.get();
        update(&mut counts);
        self.counts.set(counts);
    }

    /// Reduce an arbitrary `u64` input to its canonical representative.
    pub fn element(&self, value: u64) -> u64 {
        value % self.modulus
    }

    /// Reduce a wider input without discarding its high limb.
    pub fn element_u128(&self, value: u128) -> u64 {
        (value % u128::from(self.modulus)) as u64
    }

    pub fn zero(&self) -> u64 {
        0
    }

    pub fn one(&self) -> u64 {
        1
    }

    pub fn add(&self, lhs: u64, rhs: u64) -> u64 {
        self.tick(|c| c.additions += 1);
        self.element_u128(u128::from(lhs) + u128::from(rhs))
    }

    pub fn sub(&self, lhs: u64, rhs: u64) -> u64 {
        self.tick(|c| c.subtractions += 1);
        let lhs = self.element(lhs);
        let rhs = self.element(rhs);
        if lhs >= rhs {
            lhs - rhs
        } else {
            self.modulus - (rhs - lhs)
        }
    }

    pub fn neg(&self, value: u64) -> u64 {
        self.tick(|c| c.negations += 1);
        let value = self.element(value);
        if value == 0 {
            0
        } else {
            self.modulus - value
        }
    }

    pub fn mul(&self, lhs: u64, rhs: u64) -> u64 {
        self.tick(|c| c.multiplications += 1);
        self.element_u128(u128::from(lhs) * u128::from(rhs))
    }

    pub fn square(&self, value: u64) -> u64 {
        self.tick(|c| c.squarings += 1);
        self.element_u128(u128::from(value) * u128::from(value))
    }

    pub fn pow(&self, mut base: u64, mut exponent: u64) -> u64 {
        let mut result = 1;
        while exponent != 0 {
            if exponent & 1 == 1 {
                result = self.mul(result, base);
            }
            exponent >>= 1;
            if exponent != 0 {
                base = self.square(base);
            }
        }
        result
    }

    /// Fermat inversion.  Zero has no inverse and returns `None`.
    pub fn inverse(&self, value: u64) -> Option<u64> {
        self.tick(|c| c.inversions += 1);
        let value = self.element(value);
        (value != 0).then(|| self.pow(value, self.modulus - 2))
    }

    pub fn legendre(&self, value: u64) -> i8 {
        let value = self.element(value);
        if value == 0 {
            0
        } else if self.pow(value, (self.modulus - 1) / 2) == 1 {
            1
        } else {
            -1
        }
    }

    /// Tonelli--Shanks, including the `p = 3 mod 4` shortcut.
    pub fn sqrt(&self, value: u64) -> Option<u64> {
        let value = self.element(value);
        if value == 0 {
            return Some(0);
        }
        if self.legendre(value) != 1 {
            return None;
        }
        if self.modulus % 4 == 3 {
            return Some(self.pow(value, (self.modulus + 1) / 4));
        }

        let mut q = self.modulus - 1;
        let mut s = 0u32;
        while q & 1 == 0 {
            q >>= 1;
            s += 1;
        }
        let nonresidue = (2..self.modulus)
            .find(|&candidate| self.legendre(candidate) == -1)
            .expect("an odd prime has a quadratic nonresidue");
        let mut c = self.pow(nonresidue, q);
        let mut x = self.pow(value, (q + 1) / 2);
        let mut t = self.pow(value, q);
        let mut m = s;
        while t != 1 {
            let mut i = 1u32;
            let mut t2i = self.square(t);
            while t2i != 1 {
                t2i = self.square(t2i);
                i += 1;
                assert!(i < m, "Tonelli--Shanks exponent invariant");
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            x = self.mul(x, b);
            let b2 = self.square(b);
            t = self.mul(t, b2);
            c = b2;
            m = i;
        }
        Some(x)
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum HarnessError {
    InvalidModulus(u64),
    SingularCurve,
    OffCurve,
    NonSquareTwistFactor,
}

impl fmt::Display for HarnessError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidModulus(p) => write!(f, "{p} is not an odd prime"),
            Self::SingularCurve => write!(f, "4a^3 + 27b^2 is zero"),
            Self::OffCurve => write!(f, "coordinates are not on this curve"),
            Self::NonSquareTwistFactor => write!(f, "twist factor must be a quadratic nonresidue"),
        }
    }
}

impl Error for HarnessError {}

/// Coordinates may be constructed directly for adversarial validation tests.
/// Group operations reduce them first; derived equality itself is representation-sensitive.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct AffinePoint {
    pub x: u64,
    pub y: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(AffinePoint),
}

impl Point {
    pub fn affine(self) -> Option<AffinePoint> {
        match self {
            Self::Infinity => None,
            Self::Affine(point) => Some(point),
        }
    }
}

#[derive(Debug)]
pub struct ShortWeierstrass {
    fp: Fp,
    a: u64,
    b: u64,
}

impl ShortWeierstrass {
    pub fn new(modulus: u64, a: u64, b: u64) -> Result<Self, HarnessError> {
        let fp = Fp::new(modulus)?;
        let a = fp.element(a);
        let b = fp.element(b);
        let four_a3 = fp.mul(4, fp.mul(fp.square(a), a));
        let twenty_seven_b2 = fp.mul(27, fp.square(b));
        if fp.add(four_a3, twenty_seven_b2) == 0 {
            return Err(HarnessError::SingularCurve);
        }
        Ok(Self { fp, a, b })
    }

    pub fn field(&self) -> &Fp {
        &self.fp
    }

    pub fn a(&self) -> u64 {
        self.a
    }

    pub fn b(&self) -> u64 {
        self.b
    }

    /// Construct a point using coordinates alone; no discrete-log witness is accepted.
    pub fn point(&self, x: u64, y: u64) -> Result<AffinePoint, HarnessError> {
        let x = self.fp.element(x);
        let y = self.fp.element(y);
        let point = AffinePoint { x, y };
        if self.rhs(x) == self.fp.square(y) {
            Ok(point)
        } else {
            Err(HarnessError::OffCurve)
        }
    }

    pub fn rhs(&self, x: u64) -> u64 {
        self.fp.add(
            self.fp
                .add(self.fp.mul(self.fp.square(x), x), self.fp.mul(self.a, x)),
            self.b,
        )
    }

    pub fn contains(&self, point: &Point) -> bool {
        match point {
            Point::Infinity => true,
            Point::Affine(p) => self.rhs(p.x) == self.fp.square(p.y),
        }
    }

    fn canonical_affine(&self, point: AffinePoint) -> AffinePoint {
        AffinePoint {
            x: self.fp.element(point.x),
            y: self.fp.element(point.y),
        }
    }

    fn canonical_point(&self, point: Point) -> Point {
        match point {
            Point::Infinity => Point::Infinity,
            Point::Affine(p) => Point::Affine(self.canonical_affine(p)),
        }
    }

    fn is_canonical(&self, point: Point) -> bool {
        match point {
            Point::Infinity => true,
            Point::Affine(p) => p.x < self.fp.modulus && p.y < self.fp.modulus,
        }
    }

    pub fn negate(&self, point: Point) -> Point {
        match self.canonical_point(point) {
            Point::Infinity => Point::Infinity,
            Point::Affine(p) => Point::Affine(AffinePoint {
                x: p.x,
                y: self.fp.neg(p.y),
            }),
        }
    }

    /// Add curve points, first reducing coordinates to canonical representatives.
    /// As with most affine APIs, supplying off-curve points has no defined meaning.
    pub fn add(&self, lhs: Point, rhs: Point) -> Point {
        let (p, q) = match (self.canonical_point(lhs), self.canonical_point(rhs)) {
            (Point::Infinity, other) | (other, Point::Infinity) => return other,
            (Point::Affine(p), Point::Affine(q)) => (p, q),
        };
        if p.x == q.x {
            if self.fp.add(p.y, q.y) == 0 {
                return Point::Infinity;
            }
            return self.double(p);
        }
        let slope_num = self.fp.sub(q.y, p.y);
        let slope_den = self.fp.sub(q.x, p.x);
        let slope = self.fp.mul(
            slope_num,
            self.fp.inverse(slope_den).expect("distinct abscissae"),
        );
        self.add_with_slope(p, q, slope)
    }

    fn double(&self, p: AffinePoint) -> Point {
        if p.y == 0 {
            return Point::Infinity;
        }
        let numerator = self.fp.add(self.fp.mul(3, self.fp.square(p.x)), self.a);
        let denominator = self.fp.mul(2, p.y);
        let slope = self
            .fp
            .mul(numerator, self.fp.inverse(denominator).expect("nonzero y"));
        self.add_with_slope(p, p, slope)
    }

    fn add_with_slope(&self, p: AffinePoint, q: AffinePoint, slope: u64) -> Point {
        let x = self.fp.sub(self.fp.sub(self.fp.square(slope), p.x), q.x);
        let y = self.fp.sub(self.fp.mul(slope, self.fp.sub(p.x, x)), p.y);
        Point::Affine(AffinePoint { x, y })
    }

    pub fn double_point(&self, point: Point) -> Point {
        match self.canonical_point(point) {
            Point::Infinity => Point::Infinity,
            Point::Affine(p) => self.double(p),
        }
    }

    /// Exact unsigned double-and-add.  `u128` covers every Hasse-sized group order
    /// and scalar for a `u64` prime field.  No subgroup order or scalar witness is assumed.
    pub fn scalar_mul(&self, mut scalar: u128, point: Point) -> Point {
        let mut result = Point::Infinity;
        let mut addend = point;
        while scalar != 0 {
            if scalar & 1 == 1 {
                result = self.add(result, addend);
            }
            scalar >>= 1;
            if scalar != 0 {
                addend = self.double_point(addend);
            }
        }
        result
    }

    pub fn points_with_x(&self, x: u64) -> Vec<AffinePoint> {
        let x = self.fp.element(x);
        let Some(y) = self.fp.sqrt(self.rhs(x)) else {
            return Vec::new();
        };
        if y == 0 {
            vec![AffinePoint { x, y }]
        } else {
            let other = self.fp.neg(y);
            // Canonical fiber order makes streams independent of Tonelli--Shanks internals.
            let (low, high) = if y < other { (y, other) } else { (other, y) };
            vec![AffinePoint { x, y: low }, AffinePoint { x, y: high }]
        }
    }

    /// Exhaustive enumeration intended only for small prime fields.
    pub fn enumerate_points(&self) -> Vec<Point> {
        let mut points = vec![Point::Infinity];
        for x in 0..self.fp.modulus {
            points.extend(self.points_with_x(x).into_iter().map(Point::Affine));
        }
        points
    }

    /// Return the order by repeated addition, or `None` once `limit` is exceeded.
    pub fn point_order(&self, point: AffinePoint, limit: u128) -> Option<u128> {
        let mut current = Point::Infinity;
        for order in 1..=limit {
            current = self.add(current, Point::Affine(point));
            if current == Point::Infinity {
                return Some(order);
            }
        }
        None
    }

    /// The model `y^2 = x^3 + a*d^2*x + b*d^3` of a quadratic twist.
    pub fn quadratic_twist(&self, d: u64) -> Result<Self, HarnessError> {
        let d = self.fp.element(d);
        if self.fp.legendre(d) != -1 {
            return Err(HarnessError::NonSquareTwistFactor);
        }
        let d2 = self.fp.square(d);
        let d3 = self.fp.mul(d2, d);
        Self::new(
            self.fp.modulus,
            self.fp.mul(self.a, d2),
            self.fp.mul(self.b, d3),
        )
    }

    fn canonical_jet(&self, jet: Jet) -> Jet {
        Jet {
            value: self.fp.element(jet.value),
            derivative: self.fp.element(jet.derivative),
        }
    }

    fn is_tangent_jet(&self, point: JetPoint) -> bool {
        if !self.contains(&Point::Affine(AffinePoint {
            x: point.x.value,
            y: point.y.value,
        })) {
            return false;
        }
        self.equation_jet(point.x, point.y).derivative == 0
    }

    pub fn equation_jet(&self, x: Jet, y: Jet) -> Jet {
        let x = self.canonical_jet(x);
        let y = self.canonical_jet(y);
        y.square(&self.fp).sub(
            &self.fp,
            x.cube(&self.fp)
                .add(&self.fp, x.mul(&self.fp, Jet::constant(self.a)))
                .add(&self.fp, Jet::constant(self.b)),
        )
    }

    /// First-order point addition in the affine chart.
    ///
    /// `None` means that the input pair leaves that chart (vertical sum or doubling
    /// a two-torsion point).  Otherwise derivatives include the quotient rule for the
    /// slope.  At the diagonal the chord formula has a removable singularity only on
    /// the tangent bundle, so both inputs must be on-curve tangent jets; non-tangent
    /// diagonal inputs return `None`.  There the secant derivative is half the summed
    /// tangent-direction derivative, as required by the differential of addition.
    pub fn add_jets(&self, lhs: JetPoint, rhs: JetPoint) -> Option<JetPoint> {
        let lhs = JetPoint {
            x: self.canonical_jet(lhs.x),
            y: self.canonical_jet(lhs.y),
        };
        let rhs = JetPoint {
            x: self.canonical_jet(rhs.x),
            y: self.canonical_jet(rhs.y),
        };
        let same_x = lhs.x.value == rhs.x.value;
        if same_x && self.fp.add(lhs.y.value, rhs.y.value) == 0 {
            return None;
        }
        let (numerator, denominator) = if same_x {
            if lhs.y.value == 0 || !self.is_tangent_jet(lhs) || !self.is_tangent_jet(rhs) {
                return None;
            }
            // At the diagonal, the group law is doubling and its differential adds
            // the two input directions.  Using only one side would lose information.
            let combined = JetPoint {
                x: Jet {
                    value: lhs.x.value,
                    derivative: self.fp.add(lhs.x.derivative, rhs.x.derivative),
                },
                y: Jet {
                    value: lhs.y.value,
                    derivative: self.fp.add(lhs.y.derivative, rhs.y.derivative),
                },
            };
            (
                combined
                    .x
                    .square(&self.fp)
                    .mul(&self.fp, Jet::constant(3))
                    .add(&self.fp, Jet::constant(self.a)),
                combined.y.mul(&self.fp, Jet::constant(2)),
            )
        } else {
            (rhs.y.sub(&self.fp, lhs.y), rhs.x.sub(&self.fp, lhs.x))
        };
        let mut slope = numerator.div(&self.fp, denominator)?;
        if same_x {
            let half = (self.fp.modulus >> 1) + 1;
            slope.derivative = self.fp.mul(slope.derivative, half);
        }
        let x = slope
            .square(&self.fp)
            .sub(&self.fp, lhs.x)
            .sub(&self.fp, rhs.x);
        let y = slope
            .mul(&self.fp, lhs.x.sub(&self.fp, x))
            .sub(&self.fp, lhs.y);
        Some(JetPoint { x, y })
    }

    /// The third summation polynomial as a univariate polynomial in `x3`.
    /// Vanishing is necessary but not sufficient for an `F_p`-rational relation:
    /// abscissae with non-square curve RHS can instead describe twist points.
    /// Lift candidate coordinates and validate a [`RelationWitness`] separately.
    pub fn semaev_s3(&self, x1: u64, x2: u64) -> Polynomial {
        let sum = self.fp.add(x1, x2);
        let product = self.fp.mul(x1, x2);
        let product_minus_a = self.fp.sub(product, self.a);
        let c0 = self.fp.sub(
            self.fp.square(product_minus_a),
            self.fp.mul(self.fp.mul(4, self.b), sum),
        );
        let c1 = self.fp.sub(
            self.fp.sub(
                self.fp.mul(self.fp.mul(2, product_minus_a), sum),
                self.fp.mul(self.fp.mul(4, product), sum),
            ),
            self.fp.mul(4, self.b),
        );
        let c2 = self.fp.sub(self.fp.square(sum), self.fp.mul(4, product));
        Polynomial::new(vec![c0, c1, c2])
    }

    pub fn semaev_s3_values(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        self.semaev_s3(x1, x2).evaluate(&self.fp, x3)
    }

    /// Unordered with-replacement two-summand relations for an arbitrary target.
    /// Inputs must be canonical on-curve points; an invalid target yields no witnesses
    /// and invalid factor-base entries are skipped.
    pub fn enumerate_two_summand_witnesses(
        &self,
        factor_base: &[AffinePoint],
        target: AffinePoint,
    ) -> Vec<RelationWitness> {
        let target_point = Point::Affine(target);
        if !self.is_canonical(target_point) || !self.contains(&target_point) {
            return Vec::new();
        }
        let factor_base: Vec<_> = factor_base
            .iter()
            .copied()
            .filter(|&point| {
                let point = Point::Affine(point);
                self.is_canonical(point) && self.contains(&point)
            })
            .collect();
        let mut witnesses = Vec::new();
        for (i, &first) in factor_base.iter().enumerate() {
            for &second in &factor_base[i..] {
                let sum = self.add(Point::Affine(first), Point::Affine(second));
                if sum == Point::Affine(target) {
                    witnesses.push(RelationWitness {
                        summands: vec![first, second],
                        sum,
                    });
                }
            }
        }
        witnesses
    }
}

/// A value and its derivative along one first-order jet direction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Jet {
    pub value: u64,
    pub derivative: u64,
}

impl Jet {
    pub fn constant(value: u64) -> Self {
        Self {
            value,
            derivative: 0,
        }
    }

    pub fn variable(value: u64, derivative: u64) -> Self {
        Self { value, derivative }
    }

    pub fn add(self, fp: &Fp, rhs: Self) -> Self {
        Self {
            value: fp.add(self.value, rhs.value),
            derivative: fp.add(self.derivative, rhs.derivative),
        }
    }

    pub fn sub(self, fp: &Fp, rhs: Self) -> Self {
        Self {
            value: fp.sub(self.value, rhs.value),
            derivative: fp.sub(self.derivative, rhs.derivative),
        }
    }

    pub fn mul(self, fp: &Fp, rhs: Self) -> Self {
        Self {
            value: fp.mul(self.value, rhs.value),
            derivative: fp.add(
                fp.mul(self.derivative, rhs.value),
                fp.mul(self.value, rhs.derivative),
            ),
        }
    }

    pub fn div(self, fp: &Fp, rhs: Self) -> Option<Self> {
        let inverse = rhs.inverse(fp)?;
        Some(self.mul(fp, inverse))
    }

    pub fn square(self, fp: &Fp) -> Self {
        Self {
            value: fp.square(self.value),
            derivative: fp.mul(fp.mul(2, self.value), self.derivative),
        }
    }

    pub fn cube(self, fp: &Fp) -> Self {
        Self {
            value: fp.mul(fp.square(self.value), self.value),
            derivative: fp.mul(fp.mul(3, fp.square(self.value)), self.derivative),
        }
    }

    pub fn inverse(self, fp: &Fp) -> Option<Self> {
        let inverse = fp.inverse(self.value)?;
        Some(Self {
            value: inverse,
            derivative: fp.neg(fp.mul(self.derivative, fp.square(inverse))),
        })
    }
}

/// A jet point in the affine chart.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct JetPoint {
    pub x: Jet,
    pub y: Jet,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RelationWitness {
    pub summands: Vec<AffinePoint>,
    pub sum: Point,
}

impl RelationWitness {
    /// Verify a nonempty relation whose every coordinate is canonical and on-curve.
    /// Empty relations and algebraically consistent off-curve forgeries are rejected.
    pub fn verify(&self, curve: &ShortWeierstrass) -> bool {
        if self.summands.is_empty()
            || !curve.is_canonical(self.sum)
            || !curve.contains(&self.sum)
            || self.summands.iter().any(|&point| {
                let point = Point::Affine(point);
                !curve.is_canonical(point) || !curve.contains(&point)
            })
        {
            return false;
        }
        let computed = self.summands.iter().fold(Point::Infinity, |sum, &point| {
            curve.add(sum, Point::Affine(point))
        });
        computed == self.sum
    }
}

/// Dense univariate polynomial, constant first, with trailing zeroes removed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Polynomial {
    coefficients: Vec<u64>,
}

impl Polynomial {
    /// Construct from arbitrary coefficients, reducing before degree normalization.
    pub fn new_mod(fp: &Fp, coefficients: Vec<u64>) -> Self {
        Self::new(coefficients.into_iter().map(|c| fp.element(c)).collect())
    }

    /// Internal constructor for coefficients already canonical in the same field.
    fn new(mut coefficients: Vec<u64>) -> Self {
        while coefficients.last() == Some(&0) {
            coefficients.pop();
        }
        Self { coefficients }
    }

    pub fn coefficients(&self) -> &[u64] {
        &self.coefficients
    }

    pub fn degree(&self) -> Option<usize> {
        self.coefficients.len().checked_sub(1)
    }

    pub fn evaluate(&self, fp: &Fp, x: u64) -> u64 {
        self.coefficients
            .iter()
            .rev()
            .fold(0, |acc, &coefficient| fp.add(fp.mul(acc, x), coefficient))
    }

    pub fn derivative_mod(&self, fp: &Fp) -> Self {
        if self.coefficients.len() <= 1 {
            return Self::new(Vec::new());
        }
        Self::new(
            self.coefficients
                .iter()
                .enumerate()
                .skip(1)
                .map(|(i, &coefficient)| fp.mul(fp.element_u128(i as u128), coefficient))
                .collect(),
        )
    }

    pub fn add(&self, fp: &Fp, rhs: &Self) -> Self {
        let len = self.coefficients.len().max(rhs.coefficients.len());
        Self::new(
            (0..len)
                .map(|i| {
                    fp.add(
                        self.coefficients.get(i).copied().unwrap_or(0),
                        rhs.coefficients.get(i).copied().unwrap_or(0),
                    )
                })
                .collect(),
        )
    }

    pub fn sub(&self, fp: &Fp, rhs: &Self) -> Self {
        let len = self.coefficients.len().max(rhs.coefficients.len());
        Self::new(
            (0..len)
                .map(|i| {
                    fp.sub(
                        self.coefficients.get(i).copied().unwrap_or(0),
                        rhs.coefficients.get(i).copied().unwrap_or(0),
                    )
                })
                .collect(),
        )
    }

    pub fn mul(&self, fp: &Fp, rhs: &Self) -> Self {
        if self.coefficients.is_empty() || rhs.coefficients.is_empty() {
            return Self::new(Vec::new());
        }
        let mut coefficients = vec![0; self.coefficients.len() + rhs.coefficients.len() - 1];
        for (i, &lhs) in self.coefficients.iter().enumerate() {
            for (j, &rhs) in rhs.coefficients.iter().enumerate() {
                coefficients[i + j] = fp.add(coefficients[i + j], fp.mul(lhs, rhs));
            }
        }
        Self::new(coefficients)
    }

    pub fn div_rem(&self, fp: &Fp, divisor: &Self) -> Option<(Self, Self)> {
        let divisor_degree = divisor.degree()?;
        let divisor_lead_inverse = fp.inverse(divisor.coefficients[divisor_degree])?;
        let Some(self_degree) = self.degree() else {
            return Some((Self::new(Vec::new()), Self::new(Vec::new())));
        };
        if self_degree < divisor_degree {
            return Some((Self::new(Vec::new()), self.clone()));
        }
        let mut remainder = self.clone();
        let mut quotient = vec![0; self_degree - divisor_degree + 1];
        while let Some(degree) = remainder.degree() {
            if degree < divisor_degree {
                break;
            }
            let shift = degree - divisor_degree;
            let factor = fp.mul(remainder.coefficients[degree], divisor_lead_inverse);
            quotient[shift] = factor;
            for (i, &coefficient) in divisor.coefficients.iter().enumerate() {
                remainder.coefficients[i + shift] = fp.sub(
                    remainder.coefficients[i + shift],
                    fp.mul(factor, coefficient),
                );
            }
            remainder = Self::new(remainder.coefficients);
        }
        Some((Self::new(quotient), remainder))
    }
}

/// Deterministic SplitMix64.  Seeds and stream names are caller-controlled.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    /// A distinct, deterministic child position; the parent state is unchanged.
    /// This is stream splitting, not a claim of statistical independence: all positions
    /// still belong to SplitMix64's single full-period sequence.
    pub fn child(&self, stream: u64) -> Self {
        let mut mixer = Self::new(self.state ^ stream.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        Self::new(mixer.next_u64())
    }

    /// Uniform in `0..upper_exclusive`; rejection makes the draw count variable.
    pub fn below(&mut self, upper_exclusive: u64) -> Option<u64> {
        if upper_exclusive == 0 {
            return None;
        }
        // Rejection avoids modulo bias.
        let threshold = upper_exclusive.wrapping_neg() % upper_exclusive;
        loop {
            let value = self.next_u64();
            if value >= threshold {
                return Some(value % upper_exclusive);
            }
        }
    }

    pub fn field_element(&mut self, fp: &Fp) -> u64 {
        self.below(fp.modulus).expect("an odd prime is nonzero")
    }

    /// Uniform over affine points: choose `x` uniformly, then choose either root.
    /// A two-torsion fiber retries on one sign so every affine point has probability
    /// `1/(2p)` per accepted draw.
    pub fn point(&mut self, curve: &ShortWeierstrass) -> AffinePoint {
        let fp = curve.field();
        loop {
            let x = self.field_element(fp);
            let sign = self.next_u64() & 1;
            if let Some(y) = fp.sqrt(curve.rhs(x)) {
                if y == 0 {
                    if sign == 1 {
                        continue;
                    }
                    return AffinePoint { x, y };
                }
                return AffinePoint {
                    x,
                    y: if sign == 1 { fp.neg(y) } else { y },
                };
            }
        }
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 || n & 1 == 0 {
        return n == 2;
    }
    for p in [3u64, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n % p == 0 {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    'witness: for a in [2u64, 325, 9_375, 28_178, 450_775, 9_780_504, 1_795_265_022] {
        let a = a % n;
        if a == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = ((u128::from(x) * u128::from(x)) % u128::from(n)) as u64;
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

fn mod_pow(mut base: u64, mut exponent: u64, modulus: u64) -> u64 {
    let mut result = 1u64;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = ((u128::from(result) * u128::from(base)) % u128::from(modulus)) as u64;
        }
        exponent >>= 1;
        base = ((u128::from(base) * u128::from(base)) % u128::from(modulus)) as u64;
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    fn curve() -> ShortWeierstrass {
        ShortWeierstrass::new(97, 2, 3).unwrap()
    }

    #[test]
    fn rejects_composites_and_singular_curves() {
        assert!(matches!(Fp::new(1), Err(HarnessError::InvalidModulus(1))));
        assert!(matches!(Fp::new(2), Err(HarnessError::InvalidModulus(2))));
        assert!(matches!(Fp::new(91), Err(HarnessError::InvalidModulus(91))));
        assert!(Fp::new(u64::MAX).is_err());
        assert!(matches!(
            ShortWeierstrass::new(17, 0, 0),
            Err(HarnessError::SingularCurve)
        ));
    }

    #[test]
    fn wide_field_arithmetic_does_not_overflow() {
        // A prime larger than 2^63 exercises u128 intermediates and reduction.
        let fp = Fp::new(18_446_744_073_709_551_557).unwrap();
        let a = fp.modulus() - 2;
        let b = fp.modulus() - 3;
        assert_eq!(fp.add(a, b), fp.modulus() - 5);
        assert_eq!(fp.sub(2, 3), fp.modulus() - 1);
        assert_eq!(fp.mul(a, b), 6);
        assert_eq!(fp.mul(a, fp.inverse(a).unwrap()), 1);
        assert_eq!(fp.inverse(0), None);
    }

    #[test]
    fn counts_include_inversion_work() {
        let fp = Fp::new(97).unwrap();
        fp.reset_counts();
        assert_eq!(fp.inverse(5).unwrap(), 39);
        let counts = fp.counts();
        assert_eq!(counts.inversions, 1);
        assert!(counts.multiplications > 0);
        assert!(counts.squarings > 0);
        fp.reset_counts();
        assert_eq!(fp.counts(), FpOpCounts::default());
    }

    #[test]
    fn square_roots_cover_even_and_odd_power_of_two_cases() {
        for p in [17, 41, 97, 193] {
            let fp = Fp::new(p).unwrap();
            for x in 0..p {
                let square = fp.square(x);
                let root = fp.sqrt(square).unwrap();
                assert_eq!(fp.square(root), square);
            }
        }
        let fp = Fp::new(17).unwrap();
        assert_eq!(fp.sqrt(3), None);
    }

    #[test]
    fn coordinate_constructor_accepts_targets_without_scalars() {
        let curve = curve();
        let target = curve.point(3, 6).unwrap();
        assert!(curve.contains(&Point::Affine(target)));
        assert_eq!(curve.point(3, 7), Err(HarnessError::OffCurve));
    }

    #[test]
    fn affine_group_law_handles_exceptional_cases_and_scalars() {
        let curve = curve();
        let p = curve.point(3, 6).unwrap();
        let infinity = Point::Infinity;
        assert_eq!(curve.add(infinity, Point::Affine(p)), Point::Affine(p));
        assert_eq!(
            curve.add(Point::Affine(p), curve.negate(Point::Affine(p))),
            infinity
        );
        assert_eq!(curve.scalar_mul(0, Point::Affine(p)), infinity);
        assert_eq!(curve.scalar_mul(1, Point::Affine(p)), Point::Affine(p));
        assert_eq!(
            curve.scalar_mul(13, Point::Affine(p)),
            curve.add(
                curve.scalar_mul(8, Point::Affine(p)),
                curve.scalar_mul(5, Point::Affine(p))
            )
        );
        for point in curve.enumerate_points() {
            assert!(curve.contains(&point));
            assert_eq!(curve.add(point, curve.negate(point)), infinity);
        }
    }

    #[test]
    fn exhaustive_points_have_expected_multiplicity_and_orders() {
        let curve = curve();
        let points = curve.enumerate_points();
        assert_eq!(points.len(), 100);
        for x in 0..97 {
            let expected = match curve.field().legendre(curve.rhs(x)) {
                -1 => 0,
                0 => 1,
                1 => 2,
                _ => unreachable!(),
            };
            assert_eq!(curve.points_with_x(x).len(), expected);
        }
        let p = curve.point(3, 6).unwrap();
        let order = curve.point_order(p, 100).unwrap();
        assert_eq!(curve.scalar_mul(order, Point::Affine(p)), Point::Infinity);
        assert!(curve.point_order(p, order - 1).is_none());
    }

    #[test]
    fn quadratic_twist_uses_a_nonresidue_and_validates_its_points() {
        let curve = curve();
        let d = (2..97).find(|&d| curve.field().legendre(d) == -1).unwrap();
        let twist = curve.quadratic_twist(d).unwrap();
        assert_eq!(twist.a, curve.field().mul(curve.a, curve.field().square(d)));
        let point = twist.enumerate_points()[1].affine().unwrap();
        assert!(twist.contains(&Point::Affine(point)));
        assert!(curve.quadratic_twist(4).is_err());
    }

    #[test]
    fn polynomial_arithmetic_has_exact_division_and_derivative() {
        let fp = Fp::new(101).unwrap();
        let p = Polynomial::new(vec![1, 2, 3]);
        let q = Polynomial::new(vec![4, 1]);
        let product = p.mul(&fp, &q);
        let (quotient, remainder) = product.div_rem(&fp, &q).unwrap();
        assert_eq!(quotient, p);
        assert_eq!(remainder.degree(), None);
        assert_eq!(
            product.evaluate(&fp, 7),
            fp.mul(p.evaluate(&fp, 7), q.evaluate(&fp, 7))
        );
        assert_eq!(p.derivative_mod(&fp).coefficients(), &[2, 6]);
        let zero = Polynomial::new(vec![0, 0]);
        assert!(zero.div_rem(&fp, &zero).is_none());
        assert_eq!(q.div_rem(&fp, &p), Some((zero.clone(), q.clone())));
        assert_eq!(zero.div_rem(&fp, &p), Some((zero.clone(), zero)));
    }

    #[test]
    fn s3_matches_its_symmetric_definition() {
        let curve = curve();
        let fp = curve.field();
        for x1 in [0, 1, 3, 17, 90] {
            for x2 in [2, 4, 11, 90] {
                for x3 in [1, 5, 19, 96] {
                    let pair_sum = fp.add(fp.add(fp.mul(x1, x2), fp.mul(x1, x3)), fp.mul(x2, x3));
                    let left = fp.square(fp.sub(pair_sum, curve.a));
                    let right = fp.mul(
                        4,
                        fp.mul(
                            fp.add(fp.mul(fp.mul(x1, x2), x3), curve.b),
                            fp.add(fp.add(x1, x2), x3),
                        ),
                    );
                    assert_eq!(curve.semaev_s3_values(x1, x2, x3), fp.sub(left, right));
                }
            }
        }
    }

    #[test]
    fn s3_vanishes_for_actual_three_point_sums() {
        let curve = curve();
        let p = curve.point(3, 6).unwrap();
        let q = curve.scalar_mul(7, Point::Affine(p)).affine().unwrap();
        let r = curve
            .negate(curve.add(Point::Affine(p), Point::Affine(q)))
            .affine()
            .unwrap();
        assert_eq!(curve.semaev_s3_values(p.x, q.x, r.x), 0);
    }

    #[test]
    fn curve_equation_jet_carries_both_coordinate_derivatives() {
        let curve = curve();
        let fp = curve.field();
        let x = Jet::variable(3, 5);
        let y = Jet::variable(6, 7);
        let jet = curve.equation_jet(x, y);
        assert_eq!(jet.value, 0);
        let expected = fp.sub(
            fp.mul(fp.mul(2, 6), 7),
            fp.mul(fp.add(fp.mul(3, fp.square(3)), curve.a), 5),
        );
        assert_eq!(jet.derivative, expected);
    }

    #[test]
    fn addition_jets_match_an_explicit_directional_derivative() {
        let curve = curve();
        let fp = curve.field();
        let p = curve.point(3, 6).unwrap();
        let q = curve.scalar_mul(7, Point::Affine(p)).affine().unwrap();
        let sum = curve
            .add(Point::Affine(p), Point::Affine(q))
            .affine()
            .unwrap();
        let lhs = JetPoint {
            x: Jet::variable(p.x, 1),
            y: Jet::variable(p.y, 2),
        };
        let rhs = JetPoint {
            x: Jet::variable(q.x, 3),
            y: Jet::variable(q.y, 4),
        };
        let jet = curve.add_jets(lhs, rhs).unwrap();
        assert_eq!(jet.x.value, sum.x);
        assert_eq!(jet.y.value, sum.y);
        let slope = fp.mul(fp.sub(q.y, p.y), fp.inverse(fp.sub(q.x, p.x)).unwrap());
        let slope_derivative = fp.mul(
            fp.sub(fp.sub(4, 2), fp.mul(slope, fp.sub(3, 1))),
            fp.inverse(fp.sub(q.x, p.x)).unwrap(),
        );
        assert_eq!(
            jet.x.derivative,
            fp.sub(fp.sub(fp.mul(fp.mul(2, slope), slope_derivative), 1), 3)
        );
        assert_eq!(
            jet.y.derivative,
            fp.sub(
                fp.add(
                    fp.mul(slope_derivative, fp.sub(p.x, sum.x)),
                    fp.mul(slope, fp.sub(1, jet.x.derivative))
                ),
                2,
            )
        );
    }

    #[test]
    fn doubling_jets_include_slope_derivative_and_reject_vertical_cases() {
        let curve = curve();
        let fp = curve.field();
        let p = curve.point(3, 6).unwrap();
        let tangent = fp.mul(
            fp.add(fp.mul(3, fp.square(p.x)), curve.a),
            fp.inverse(fp.mul(2, p.y)).unwrap(),
        );
        let input = JetPoint {
            x: Jet::variable(p.x, 2),
            y: Jet::variable(p.y, fp.mul(2, tangent)),
        };
        let jet = curve.add_jets(input, input).unwrap();
        assert_eq!(
            Point::Affine(AffinePoint {
                x: jet.x.value,
                y: jet.y.value
            }),
            curve.double_point(Point::Affine(p))
        );
        assert_ne!(jet.x.derivative, 0);
        let two_torsion = (0..97)
            .find_map(|x| {
                curve
                    .points_with_x(x)
                    .into_iter()
                    .find(|point| point.y == 0)
            })
            .expect("the 100-point curve has a two-torsion point");
        let jet = JetPoint {
            x: Jet::variable(two_torsion.x, 0),
            y: Jet::constant(0),
        };
        assert_eq!(curve.add_jets(jet, jet), None);
        assert_eq!(
            curve.add_jets(
                input,
                JetPoint {
                    x: input.x,
                    y: Jet::variable(p.y, 0)
                }
            ),
            None
        );
    }

    #[test]
    fn diagonal_addition_jet_is_the_differential_of_doubling() {
        let curve = curve();
        let fp = curve.field();
        let p = curve.point(3, 6).unwrap();
        let tangent_slope = fp.mul(
            fp.add(fp.mul(3, fp.square(p.x)), curve.a),
            fp.inverse(fp.mul(2, p.y)).unwrap(),
        );
        let input = |direction| JetPoint {
            x: Jet::variable(p.x, direction),
            y: Jet::variable(p.y, fp.mul(tangent_slope, direction)),
        };
        let actual = curve.add_jets(input(1), input(2)).unwrap();
        let expected = curve.add_jets(input(3), input(0)).unwrap();
        assert_eq!(actual, expected);
    }

    #[test]
    fn relation_enumeration_returns_only_verifying_witnesses() {
        let curve = curve();
        let target = curve
            .scalar_mul(19, Point::Affine(curve.point(3, 6).unwrap()))
            .affine()
            .unwrap();
        let factor_base: Vec<_> = curve
            .enumerate_points()
            .into_iter()
            .filter_map(Point::affine)
            .collect();
        let witnesses = curve.enumerate_two_summand_witnesses(&factor_base, target);
        assert!(!witnesses.is_empty());
        assert!(witnesses.iter().all(|witness| witness.verify(&curve)));
        assert!(witnesses
            .iter()
            .all(|witness| witness.sum == Point::Affine(target)));
    }

    #[test]
    fn splitmix_is_repeatable_children_are_deterministic_and_ranges_are_valid() {
        let mut a = SplitMix64::new(0x1234);
        let mut b = SplitMix64::new(0x1234);
        assert_eq!(a.next_u64(), b.next_u64());
        let mut child_a = a.child(9);
        let mut child_b = b.child(9);
        assert_eq!(child_a.next_u64(), child_b.next_u64());
        assert_eq!(a.next_u64(), b.next_u64());
        assert_eq!(a.below(0), None);
        for _ in 0..100 {
            assert!(a.below(7).unwrap() < 7);
        }
    }

    #[test]
    fn sampled_points_are_on_curve_for_caller_selected_seed() {
        let curve = curve();
        let mut rng = SplitMix64::new(777);
        for _ in 0..20 {
            let point = rng.point(&curve);
            assert!(curve.contains(&Point::Affine(point)));
        }
    }

    fn tangent_jet(curve: &ShortWeierstrass, point: AffinePoint, direction: u64) -> JetPoint {
        let fp = curve.field();
        let slope = fp.mul(
            fp.add(fp.mul(3, fp.square(point.x)), curve.a),
            fp.inverse(fp.mul(2, point.y)).expect("not two-torsion"),
        );
        JetPoint {
            x: Jet::variable(point.x, direction),
            y: Jet::variable(point.y, fp.mul(slope, direction)),
        }
    }

    /// Independent dual-number doubling oracle, not a call to `add_jets`.
    fn doubling_jet_oracle(curve: &ShortWeierstrass, input: JetPoint) -> JetPoint {
        let fp = curve.field();
        let slope_value = fp.mul(
            fp.add(fp.mul(3, fp.square(input.x.value)), curve.a),
            fp.inverse(fp.mul(2, input.y.value)).unwrap(),
        );
        let slope_derivative = fp.mul(
            fp.sub(
                fp.mul(fp.mul(6, input.x.value), input.x.derivative),
                fp.mul(slope_value, fp.mul(2, input.y.derivative)),
            ),
            fp.inverse(fp.mul(2, input.y.value)).unwrap(),
        );
        let doubled = curve
            .double_point(Point::Affine(AffinePoint {
                x: input.x.value,
                y: input.y.value,
            }))
            .affine()
            .unwrap();
        let x_derivative = fp.sub(
            fp.mul(fp.mul(2, slope_value), slope_derivative),
            fp.mul(2, input.x.derivative),
        );
        let y_derivative = fp.sub(
            fp.add(
                fp.mul(slope_derivative, fp.sub(input.x.value, doubled.x)),
                fp.mul(slope_value, fp.sub(input.x.derivative, x_derivative)),
            ),
            input.y.derivative,
        );
        JetPoint {
            x: Jet::variable(doubled.x, x_derivative),
            y: Jet::variable(doubled.y, y_derivative),
        }
    }

    #[test]
    fn diagonal_jet_known_answers_and_independent_doubling_oracle() {
        let curve = curve();
        let p = curve.point(3, 6).unwrap();
        let u = tangent_jet(&curve, p, 1);
        let zero = tangent_jet(&curve, p, 0);
        assert_eq!(
            curve.add_jets(u, zero).unwrap(),
            JetPoint {
                x: Jet::variable(80, 34),
                y: Jet::variable(10, 32)
            }
        );
        assert_eq!(
            curve.add_jets(u, u).unwrap(),
            JetPoint {
                x: Jet::variable(80, 68),
                y: Jet::variable(10, 64)
            }
        );
        for point in curve
            .enumerate_points()
            .into_iter()
            .filter_map(Point::affine)
        {
            if point.y == 0 {
                continue;
            }
            for direction in [0, 1, 2, 19, 96] {
                let input = tangent_jet(&curve, point, direction);
                assert_eq!(
                    curve.add_jets(input, input).unwrap(),
                    doubling_jet_oracle(&curve, input)
                );
            }
        }
    }

    #[test]
    fn every_returned_tangent_sum_obeys_curve_and_differential_identities() {
        let curve = curve();
        let fp = curve.field();
        let points: Vec<_> = curve
            .enumerate_points()
            .into_iter()
            .filter_map(Point::affine)
            .collect();
        for &p in &points {
            for &q in &points {
                if p.y == 0 || q.y == 0 {
                    continue;
                }
                let Some(sum) =
                    curve.add_jets(tangent_jet(&curve, p, 1), tangent_jet(&curve, q, 1))
                else {
                    continue;
                };
                assert_eq!(curve.equation_jet(sum.x, sum.y).derivative, 0);
                assert_eq!(
                    fp.mul(sum.x.derivative, fp.mul(p.y, q.y)),
                    fp.mul(sum.y.value, fp.add(q.y, p.y)),
                    "invariant differential for {p:?} + {q:?}"
                );
                assert_eq!(
                    curve.add_jets(tangent_jet(&curve, p, 1), tangent_jet(&curve, q, 1)),
                    curve.add_jets(tangent_jet(&curve, q, 1), tangent_jet(&curve, p, 1))
                );
            }
        }
    }

    #[test]
    fn seeded_jet_associativity_and_repeated_addition_chain_rule() {
        let curve = curve();
        let points: Vec<_> = curve
            .enumerate_points()
            .into_iter()
            .filter_map(Point::affine)
            .collect();
        let mut rng = SplitMix64::new(0x51e7);
        for _ in 0..40 {
            let p = points[rng.below(points.len() as u64).unwrap() as usize];
            let q = points[rng.below(points.len() as u64).unwrap() as usize];
            let r = points[rng.below(points.len() as u64).unwrap() as usize];
            if p.y == 0 || q.y == 0 || r.y == 0 {
                continue;
            }
            let pj = tangent_jet(&curve, p, 1);
            let qj = tangent_jet(&curve, q, 1);
            let rj = tangent_jet(&curve, r, 1);
            let left = curve.add_jets(pj, qj).and_then(|pq| curve.add_jets(pq, rj));
            let right = curve.add_jets(qj, rj).and_then(|qr| curve.add_jets(pj, qr));
            // `None` also represents an intermediate infinity, which this affine-only
            // jet API cannot compose. Compare whenever both associations stay affine.
            if let (Some(left), Some(right)) = (left, right) {
                assert_eq!(left, right);
            }

            let pp = curve.add_jets(pj, pj).unwrap();
            let via_left = curve.add_jets(pp, pj);
            let via_right = curve.add_jets(pj, pp);
            assert_eq!(via_left, via_right);
        }
    }

    #[test]
    fn relation_verification_rejects_forged_empty_offcurve_and_noncanonical_witnesses() {
        let curve = curve();
        let p = curve.point(3, 6).unwrap();
        let forged = RelationWitness {
            summands: vec![AffinePoint { x: 1, y: 1 }],
            sum: Point::Affine(AffinePoint { x: 1, y: 1 }),
        };
        assert!(!forged.verify(&curve));
        assert!(!RelationWitness {
            summands: vec![],
            sum: Point::Infinity
        }
        .verify(&curve));
        assert!(!RelationWitness {
            summands: vec![p],
            sum: Point::Affine(AffinePoint { x: 100, y: 6 }),
        }
        .verify(&curve));
        assert!(!RelationWitness {
            summands: vec![AffinePoint { x: 100, y: 6 }],
            sum: Point::Affine(p),
        }
        .verify(&curve));
        assert!(RelationWitness {
            summands: vec![p],
            sum: Point::Affine(p)
        }
        .verify(&curve));
        assert!(curve
            .enumerate_two_summand_witnesses(&[AffinePoint { x: 1, y: 1 }], p)
            .is_empty());
        assert!(curve
            .enumerate_two_summand_witnesses(&[p], AffinePoint { x: 100, y: 6 })
            .is_empty());
    }

    #[test]
    fn public_arithmetic_boundaries_canonicalize_coordinates_and_polynomial_coefficients() {
        let curve = curve();
        let p = curve.point(100, 6).unwrap();
        assert_eq!(p, curve.point(3, 6).unwrap());
        let noncanonical = Point::Affine(AffinePoint { x: 100, y: 6 });
        assert_eq!(
            curve.double_point(noncanonical),
            curve.add(noncanonical, Point::Affine(p))
        );
        let input = tangent_jet(&curve, p, 1);
        let shifted = JetPoint {
            x: Jet::variable(input.x.value + 97, input.x.derivative + 97),
            y: Jet::variable(input.y.value + 194, input.y.derivative + 194),
        };
        assert_eq!(
            curve.add_jets(shifted, shifted),
            curve.add_jets(input, input)
        );

        let fp = curve.field();
        let polynomial = Polynomial::new_mod(fp, vec![1, 97, 194]);
        assert_eq!(polynomial.coefficients(), &[1]);
        assert_eq!(polynomial.degree(), Some(0));
        let dividend = Polynomial::new_mod(fp, vec![5, 6, 7]);
        let (quotient, remainder) = dividend.div_rem(fp, &polynomial).unwrap();
        assert_eq!(quotient.coefficients(), &[5, 6, 7]);
        assert_eq!(remainder.degree(), None);
    }

    #[test]
    fn exact_counter_known_answers_make_accounting_boundary_explicit() {
        let fp = Fp::new(97).unwrap();
        assert_eq!(fp.counts(), FpOpCounts::default());
        let curve = curve();
        assert_eq!(
            curve.field().counts(),
            FpOpCounts {
                additions: 1,
                subtractions: 0,
                multiplications: 3,
                squarings: 2,
                negations: 0,
                inversions: 0,
            }
        );
        let p = curve.point(3, 6).unwrap();
        let q = curve.scalar_mul(7, Point::Affine(p)).affine().unwrap();
        curve.field().reset_counts();
        curve.add(Point::Affine(p), Point::Affine(q));
        assert_eq!(
            curve.field().counts(),
            FpOpCounts {
                additions: 0,
                subtractions: 6,
                multiplications: 8,
                squarings: 7,
                negations: 0,
                inversions: 1,
            }
        );
        curve.field().reset_counts();
        curve.double_point(Point::Affine(p));
        assert_eq!(
            curve.field().counts(),
            FpOpCounts {
                additions: 1,
                subtractions: 4,
                multiplications: 10,
                squarings: 8,
                negations: 0,
                inversions: 1,
            }
        );
        let fp = Fp::new(103).unwrap();
        let root = fp.sqrt(4).unwrap();
        assert_eq!(fp.square(root), 4);
        let counts = fp.counts();
        assert_eq!(counts.multiplications, 7);
        assert_eq!(counts.squarings, 10);
        assert_eq!(
            fp.counts(),
            FpOpCounts {
                additions: 0,
                subtractions: 0,
                multiplications: 7,
                squarings: 10,
                negations: 0,
                inversions: 0,
            }
        );
    }

    #[test]
    fn tonelli_roundtrips_at_large_two_adic_valuations() {
        for p in [257, 7_681, 12_289, 40_961, 65_537] {
            let fp = Fp::new(p).unwrap();
            for x in 0..p {
                let square = fp.square(x);
                let root = fp.sqrt(square).unwrap();
                assert_eq!(fp.square(root), square);
            }
            let nonresidue = (2..p).find(|&x| fp.legendre(x) == -1).unwrap();
            assert_eq!(fp.sqrt(nonresidue), None);
        }
    }

    #[test]
    fn point_count_twist_sum_and_twist_fiber_known_answers() {
        for p in [7, 11, 19, 31] {
            if p % 4 == 3 {
                assert_eq!(
                    ShortWeierstrass::new(p, 1, 0)
                        .unwrap()
                        .enumerate_points()
                        .len() as u64,
                    p + 1
                );
            }
            if p % 3 == 2 {
                assert_eq!(
                    ShortWeierstrass::new(p, 0, 1)
                        .unwrap()
                        .enumerate_points()
                        .len() as u64,
                    p + 1
                );
            }
        }
        for (p, a, b) in [(17, 2, 2), (19, 1, 2), (31, 2, 3), (97, 2, 3)] {
            let curve = ShortWeierstrass::new(p, a, b).unwrap();
            let d = (2..p).find(|&x| curve.field().legendre(x) == -1).unwrap();
            let twist = curve.quadratic_twist(d).unwrap();
            assert_eq!(
                curve.enumerate_points().len() + twist.enumerate_points().len(),
                (2 * p + 2) as usize
            );
            for x in 0..p {
                let original = curve.rhs(x);
                let twisted = twist.rhs(curve.field().mul(d, x));
                assert_eq!(
                    twisted,
                    curve.field().mul(curve.field().pow(d, 3), original)
                );
                if original != 0 {
                    assert_eq!(
                        curve.field().legendre(twisted),
                        -curve.field().legendre(original)
                    );
                }
            }
        }
    }

    #[test]
    fn s3_roots_are_exactly_the_plus_and_minus_abscissae() {
        let curve = curve();
        let points: Vec<_> = curve
            .enumerate_points()
            .into_iter()
            .filter_map(Point::affine)
            .collect();
        let mut rng = SplitMix64::new(0x533);
        for _ in 0..50 {
            let p = points[rng.below(points.len() as u64).unwrap() as usize];
            let q = points[rng.below(points.len() as u64).unwrap() as usize];
            let sum = curve.add(Point::Affine(p), Point::Affine(q));
            let difference = curve.add(Point::Affine(p), curve.negate(Point::Affine(q)));
            let polynomial = curve.semaev_s3(p.x, q.x);
            for x in 0..97 {
                let expected = sum.affine().is_some_and(|r| r.x == x)
                    || difference.affine().is_some_and(|r| r.x == x);
                assert_eq!(polynomial.evaluate(curve.field(), x) == 0, expected);
            }
            for root in [sum, difference].into_iter().filter_map(Point::affine) {
                let factor = Polynomial::new_mod(curve.field(), vec![curve.field().neg(root.x), 1]);
                assert_eq!(
                    polynomial
                        .div_rem(curve.field(), &factor)
                        .unwrap()
                        .1
                        .degree(),
                    None
                );
            }
        }
    }

    #[test]
    fn seeded_group_axioms_and_scalar_composition() {
        let curve = curve();
        let points: Vec<_> = curve
            .enumerate_points()
            .into_iter()
            .filter_map(Point::affine)
            .collect();
        let mut rng = SplitMix64::new(0x6a09);
        for _ in 0..60 {
            let p = points[rng.below(points.len() as u64).unwrap() as usize];
            let q = points[rng.below(points.len() as u64).unwrap() as usize];
            let r = points[rng.below(points.len() as u64).unwrap() as usize];
            assert_eq!(
                curve.add(
                    curve.add(Point::Affine(p), Point::Affine(q)),
                    Point::Affine(r)
                ),
                curve.add(
                    Point::Affine(p),
                    curve.add(Point::Affine(q), Point::Affine(r))
                )
            );
            assert_eq!(
                curve.add(Point::Affine(p), Point::Affine(q)),
                curve.add(Point::Affine(q), Point::Affine(p))
            );
            let m = rng.below(20).unwrap() as u128;
            let n = rng.below(20).unwrap() as u128;
            assert_eq!(
                curve.scalar_mul(m + n, Point::Affine(p)),
                curve.add(
                    curve.scalar_mul(m, Point::Affine(p)),
                    curve.scalar_mul(n, Point::Affine(p))
                )
            );
            assert_eq!(
                curve.scalar_mul(m * n, Point::Affine(p)),
                curve.scalar_mul(m, curve.scalar_mul(n, Point::Affine(p)))
            );
            assert_eq!(curve.scalar_mul(100, Point::Affine(p)), Point::Infinity);
        }
        let order_five = curve.point(3, 6).unwrap();
        assert_eq!(
            curve.scalar_mul(u128::MAX, Point::Affine(order_five)),
            curve.scalar_mul(u128::MAX % 5, Point::Affine(order_five))
        );
    }

    #[test]
    fn seeded_polynomial_division_and_leibniz_properties() {
        let fp = Fp::new(97).unwrap();
        let mut rng = SplitMix64::new(0x901);
        for _ in 0..100 {
            let f = Polynomial::new_mod(&fp, (0..8).map(|_| rng.field_element(&fp)).collect());
            let mut divisor =
                Polynomial::new_mod(&fp, (0..4).map(|_| rng.field_element(&fp)).collect());
            if divisor.degree().is_none() {
                divisor = Polynomial::new_mod(&fp, vec![1]);
            }
            let (q, r) = f.div_rem(&fp, &divisor).unwrap();
            assert_eq!(q.mul(&fp, &divisor).add(&fp, &r), f);
            assert!(r
                .degree()
                .is_none_or(|degree| degree < divisor.degree().unwrap()));
            assert_eq!(
                f.mul(&fp, &divisor).derivative_mod(&fp),
                f.derivative_mod(&fp)
                    .mul(&fp, &divisor)
                    .add(&fp, &f.mul(&fp, &divisor.derivative_mod(&fp)))
            );
        }
    }

    #[test]
    fn sampler_covers_every_affine_point_and_both_fiber_signs() {
        use std::collections::BTreeMap;
        let curve = curve();
        let expected: Vec<_> = curve
            .enumerate_points()
            .into_iter()
            .filter_map(Point::affine)
            .collect();
        let mut counts = BTreeMap::new();
        let mut rng = SplitMix64::new(0x5eed);
        for _ in 0..20_000 {
            *counts.entry(rng.point(&curve)).or_insert(0u32) += 1;
        }
        assert_eq!(counts.len(), expected.len());
        for point in expected {
            let count = counts.get(&point).copied().unwrap_or(0);
            assert!(
                (120..=300).contains(&count),
                "count for {point:?} was {count}"
            );
            assert!(counts.contains_key(&AffinePoint {
                x: point.x,
                y: curve.field().neg(point.y)
            }));
        }
    }

    #[test]
    fn splitmix_and_sampled_point_snapshots() {
        let mut rng = SplitMix64::new(0);
        assert_eq!(rng.next_u64(), 0xe220_a839_7b1d_cdaf);
        let curve = curve();
        let mut rng = SplitMix64::new(777);
        let sampled: Vec<_> = (0..8).map(|_| rng.point(&curve)).collect();
        assert_eq!(
            sampled,
            vec![
                AffinePoint { x: 28, y: 34 },
                AffinePoint { x: 91, y: 58 },
                AffinePoint { x: 74, y: 20 },
                AffinePoint { x: 70, y: 32 },
                AffinePoint { x: 3, y: 6 },
                AffinePoint { x: 17, y: 87 },
                AffinePoint { x: 32, y: 90 },
                AffinePoint { x: 29, y: 54 },
            ]
        );
    }

    #[test]
    fn seeded_outputs_and_operation_counts_are_deterministic() {
        let run = || {
            let curve = curve();
            curve.field().reset_counts();
            let mut rng = SplitMix64::new(0x1234_5678);
            let points: Vec<_> = (0..12).map(|_| rng.point(&curve)).collect();
            (points, curve.field().counts())
        };
        assert_eq!(run(), run());
    }
}
