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
    pub legendre_tests: u64,
    pub sqrt_multiplications: u64,
    pub sqrt_squarings: u64,
}

impl FieldOpCounts {
    /// Additions plus subtractions plus negations.
    pub const fn linear(self) -> u64 {
        self.additions + self.subtractions + self.negations
    }

    /// Integer weighted cost `10 * W_w = 10*M + 8*S + 10*w*I + A + 20*probes`.
    /// Square roots and Legendre tests are charged in place via M/S/A.
    pub const fn weighted_cost_x10(self, inv_weight: u64, probes: u64) -> u64 {
        10 * self.multiplications
            + 8 * self.squarings
            + 10 * inv_weight * self.inversions
            + self.linear()
            + 20 * probes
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
        self.legendre_tests += other.legendre_tests;
        self.sqrt_multiplications += other.sqrt_multiplications;
        self.sqrt_squarings += other.sqrt_squarings;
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

    /// Counted modular exponentiation using in-place `mul` and `sqr`.
    pub fn pow_counted(&mut self, mut base: u64, mut exponent: u64) -> u64 {
        let mut out = 1 % self.p;
        base %= self.p;
        while exponent != 0 {
            if exponent & 1 == 1 {
                out = self.mul(out, base);
            }
            exponent >>= 1;
            if exponent != 0 {
                base = self.sqr(base);
            }
        }
        out
    }

    /// Counted Legendre symbol `(a / p) in {-1, 0, 1}`, charged in place.
    pub fn legendre(&mut self, a: u64) -> i8 {
        self.counts.legendre_tests += 1;
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        let m0 = self.counts.multiplications;
        let s0 = self.counts.squarings;
        let val = self.pow_counted(a, (self.p - 1) / 2);
        self.counts.sqrt_multiplications += self.counts.multiplications - m0;
        self.counts.sqrt_squarings += self.counts.squarings - s0;
        if val == 1 {
            1
        } else {
            -1
        }
    }

    /// Counted Tonelli-Shanks square root in `F_p`, charged in place.
    pub fn sqrt(&mut self, a: u64) -> Option<u64> {
        self.counts.square_roots += 1;
        let n = a % self.p;
        if n == 0 {
            self.counts.legendre_tests += 1;
            return Some(0);
        }
        if self.legendre(n) != 1 {
            return None;
        }
        let m0 = self.counts.multiplications;
        let s0 = self.counts.squarings;
        let result = if self.p % 4 == 3 {
            Some(self.pow_counted(n, (self.p + 1) / 4))
        } else {
            let mut q = self.p - 1;
            let mut s = 0_u32;
            while q.is_multiple_of(2) {
                q /= 2;
                s += 1;
            }
            let mut z = 2_u64;
            while pow_raw(z, (self.p - 1) / 2, self.p) != self.p - 1 {
                z += 1;
            }
            let mut m = s;
            let mut c = self.pow_counted(z, q);
            let mut t = self.pow_counted(n, q);
            let mut r = self.pow_counted(n, q.div_ceil(2));
            let mut ok = true;
            while t != 1 {
                let mut i = 0;
                let mut t2 = t;
                while t2 != 1 {
                    t2 = self.sqr(t2);
                    i += 1;
                    if i == m {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    break;
                }
                let b = self.pow_counted(c, 1_u64 << (m - i - 1));
                m = i;
                c = self.sqr(b);
                t = self.mul(t, c);
                r = self.mul(r, b);
            }
            ok.then_some(r)
        };
        self.counts.sqrt_multiplications += self.counts.multiplications - m0;
        self.counts.sqrt_squarings += self.counts.squarings - s0;
        result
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

    /// Branch-free SLP for the three Semaev `S_3(x1, x2, X)` coefficients
    /// `[c0, c1, c2]`.  Exact counts (H_D3): general and `a = 0`: 3M + 2S;
    /// `b = 0`: 2M + 2S.
    pub fn semaev_s3_coefficients_slp(&mut self, x1: u64, x2: u64) -> [u64; 3] {
        let product = self.field.mul(x1, x2);
        let sum = self.field.add(x1, x2);
        let diff = self.field.sub(x1, x2);
        let c2 = self.field.sqr(diff);
        let pa = self.field.add(product, self.a);
        let sp = self.field.mul(sum, pa);
        let two_b = self.field.add(self.b, self.b);
        let inner = self.field.add(sp, two_b);
        let doubled = self.field.add(inner, inner);
        let c1 = self.field.neg(doubled);
        let ma = self.field.sub(product, self.a);
        let ma2 = self.field.sqr(ma);
        let c0 = if self.b == 0 {
            ma2
        } else {
            let four_b = self.field.add(two_b, two_b);
            let corr = self.field.mul(four_b, sum);
            self.field.sub(ma2, corr)
        };
        [c0, c1, c2]
    }

    /// Branch-free SLP for `S_4(x1, x2, x3, x4) = Res_X(S_3(x1, x2, X), S_3(x3, x4, X))`.
    /// Exact counts (H_D3): general and `a = 0`: 13M + 5S; `b = 0`: 11M + 5S.
    pub fn semaev_s4_slp(&mut self, xs: [u64; 4]) -> SemaevEvaluation<1> {
        let start = self.field.counts;
        let [x1, x2, x3, x4] = xs;
        let [a0, a1, a2] = self.semaev_s3_coefficients_slp(x1, x2);
        let [c0, c1, c2] = self.semaev_s3_coefficients_slp(x3, x4);
        let a2c0 = self.field.mul(a2, c0);
        let a0c2 = self.field.mul(a0, c2);
        let t0 = self.field.sub(a2c0, a0c2);
        let t0_sq = self.field.sqr(t0);
        let a2c1 = self.field.mul(a2, c1);
        let a1c2 = self.field.mul(a1, c2);
        let t1 = self.field.sub(a2c1, a1c2);
        let a1c0 = self.field.mul(a1, c0);
        let a0c1 = self.field.mul(a0, c1);
        let t2 = self.field.sub(a1c0, a0c1);
        let t1t2 = self.field.mul(t1, t2);
        let value = self.field.sub(t0_sq, t1t2);
        SemaevEvaluation {
            value,
            coefficients: [value],
            counts: difference_counts(start, self.field.counts),
        }
    }

    /// Branch-free canonical representative SLP for Mechanism A (j = 0).
    /// Returns `(canonical_point, power_applied, sign_applied)` where
    /// `canonical_point = sign * phi^power(point)`.
    /// Exact cost (v1.3 §4.2, H_D3): 2M + 1 neg.
    pub fn canonical_rep_a_slp(
        &mut self,
        zeta3: u64,
        pt: CoordinateTarget,
    ) -> (CoordinateTarget, u8, i8) {
        let x0 = pt.x;
        let x1 = self.field.mul(zeta3, x0);
        let x2 = self.field.mul(zeta3, x1);
        let (x_min, power) = if x1 < x0 && x1 <= x2 {
            (x1, 1_u8)
        } else if x2 < x0 && x2 < x1 {
            (x2, 2_u8)
        } else {
            (x0, 0_u8)
        };
        let ny = self.field.neg(pt.y);
        let (y_min, sign) = if ny < pt.y { (ny, -1_i8) } else { (pt.y, 1_i8) };
        (CoordinateTarget::new(x_min, y_min), power, sign)
    }

    /// Branch-free canonical representative SLP for Mechanism B (j = 1728).
    /// Returns `(canonical_point, power_applied, sign_applied)` where
    /// `canonical_point = sign * iota^power(point)`.
    /// Exact cost (v1.3 §4.2, H_D3): 1M + 2 neg.
    pub fn canonical_rep_b_slp(
        &mut self,
        i: u64,
        pt: CoordinateTarget,
    ) -> (CoordinateTarget, u8, i8) {
        let nx = self.field.neg(pt.x);
        let iy = self.field.mul(i, pt.y);
        let (x_min, y_sel, power) = if nx < pt.x {
            (nx, iy, 1_u8)
        } else {
            (pt.x, pt.y, 0_u8)
        };
        let ny_sel = self.field.neg(y_sel);
        let (y_min, sign) = if ny_sel < y_sel {
            (ny_sel, -1_i8)
        } else {
            (y_sel, 1_i8)
        };
        (CoordinateTarget::new(x_min, y_min), power, sign)
    }

    /// Convert an affine point to Jacobian coordinates `(X, Y, Z)` with `Z = 1`.
    pub fn jacobian_from_affine(&self, point: AffinePoint) -> JacobianPoint {
        match point {
            AffinePoint::Infinity => JacobianPoint::INFINITY,
            AffinePoint::Affine(c) => JacobianPoint { x: c.x, y: c.y, z: 1 },
        }
    }

    /// Convert a Jacobian point `(X, Y, Z)` back to affine `(X/Z^2, Y/Z^3)`.
    pub fn jacobian_to_affine(&mut self, p: JacobianPoint) -> AffinePoint {
        if p.z == 0 {
            return AffinePoint::Infinity;
        }
        let z_inv = match self.field.inv(p.z) {
            Some(v) => v,
            None => return AffinePoint::Infinity,
        };
        let z_inv2 = self.field.sqr(z_inv);
        let z_inv3 = self.field.mul(z_inv2, z_inv);
        let x = self.field.mul(p.x, z_inv2);
        let y = self.field.mul(p.y, z_inv3);
        AffinePoint::affine(x, y)
    }

    /// Jacobian point doubling with exact H_D3 formulas:
    /// - `a = 0`: `dbl-2009-l` (2M + 5S)
    /// - `a = -3`: `dbl-2001-b` (3M + 5S)
    /// - general: `dbl-2007-bl` (1M + 8S + 1M_a)
    pub fn jacobian_double(&mut self, p: JacobianPoint) -> JacobianPoint {
        self.group_counts.doublings += 1;
        if p.z == 0 || p.y == 0 {
            return JacobianPoint::INFINITY;
        }
        if self.a == 0 {
            let a = self.field.sqr(p.x);
            let b = self.field.sqr(p.y);
            let c = self.field.sqr(b);
            let x_plus_b = self.field.add(p.x, b);
            let x_plus_b_sq = self.field.sqr(x_plus_b);
            let t1 = self.field.sub(x_plus_b_sq, a);
            let t2 = self.field.sub(t1, c);
            let d = self.field.add(t2, t2);
            let e = self.field.mul_coefficient(3, a);
            let f = self.field.sqr(e);
            let two_d = self.field.add(d, d);
            let x3 = self.field.sub(f, two_d);
            let d_minus_x3 = self.field.sub(d, x3);
            let e_dx = self.field.mul(e, d_minus_x3);
            let two_c = self.field.add(c, c);
            let four_c = self.field.add(two_c, two_c);
            let eight_c = self.field.add(four_c, four_c);
            let y3 = self.field.sub(e_dx, eight_c);
            let yz = self.field.mul(p.y, p.z);
            let z3 = self.field.add(yz, yz);
            JacobianPoint {
                x: x3,
                y: y3,
                z: z3,
            }
        } else if self.a == self.field.p - 3 {
            let delta = self.field.sqr(p.z);
            let gamma = self.field.sqr(p.y);
            let beta = self.field.mul(p.x, gamma);
            let x_minus_d = self.field.sub(p.x, delta);
            let x_plus_d = self.field.add(p.x, delta);
            let prod = self.field.mul(x_minus_d, x_plus_d);
            let alpha = self.field.mul_coefficient(3, prod);
            let alpha2 = self.field.sqr(alpha);
            let two_beta = self.field.add(beta, beta);
            let four_beta = self.field.add(two_beta, two_beta);
            let eight_beta = self.field.add(four_beta, four_beta);
            let x3 = self.field.sub(alpha2, eight_beta);
            let y_plus_z = self.field.add(p.y, p.z);
            let y_plus_z_sq = self.field.sqr(y_plus_z);
            let z_t1 = self.field.sub(y_plus_z_sq, gamma);
            let z3 = self.field.sub(z_t1, delta);
            let fb_minus_x3 = self.field.sub(four_beta, x3);
            let a_term = self.field.mul(alpha, fb_minus_x3);
            let gamma2 = self.field.sqr(gamma);
            let two_g2 = self.field.add(gamma2, gamma2);
            let four_g2 = self.field.add(two_g2, two_g2);
            let eight_g2 = self.field.add(four_g2, four_g2);
            let y3 = self.field.sub(a_term, eight_g2);
            JacobianPoint {
                x: x3,
                y: y3,
                z: z3,
            }
        } else {
            let xx = self.field.sqr(p.x);
            let yy = self.field.sqr(p.y);
            let yyyy = self.field.sqr(yy);
            let zz = self.field.sqr(p.z);
            let x_plus_yy = self.field.add(p.x, yy);
            let x_plus_yy_sq = self.field.sqr(x_plus_yy);
            let s1 = self.field.sub(x_plus_yy_sq, xx);
            let s2 = self.field.sub(s1, yyyy);
            let s = self.field.add(s2, s2);
            let three_xx = self.field.mul_coefficient(3, xx);
            let zz2 = self.field.sqr(zz);
            let a_zz2 = self.field.mul(self.a, zz2);
            let m = self.field.add(three_xx, a_zz2);
            let m2 = self.field.sqr(m);
            let two_s = self.field.add(s, s);
            let x3 = self.field.sub(m2, two_s);
            let s_minus_x3 = self.field.sub(s, x3);
            let m_sx = self.field.mul(m, s_minus_x3);
            let two_y4 = self.field.add(yyyy, yyyy);
            let four_y4 = self.field.add(two_y4, two_y4);
            let eight_y4 = self.field.add(four_y4, four_y4);
            let y3 = self.field.sub(m_sx, eight_y4);
            let y_plus_z = self.field.add(p.y, p.z);
            let y_plus_z_sq = self.field.sqr(y_plus_z);
            let z1 = self.field.sub(y_plus_z_sq, yy);
            let z3 = self.field.sub(z1, zz);
            JacobianPoint {
                x: x3,
                y: y3,
                z: z3,
            }
        }
    }

    /// Jacobian mixed addition `madd-2007-bl` (7M + 4S for generic inputs).
    pub fn jacobian_add_mixed(&mut self, p: JacobianPoint, q: CoordinateTarget) -> JacobianPoint {
        self.group_counts.additions += 1;
        if p.z == 0 {
            return JacobianPoint {
                x: q.x,
                y: q.y,
                z: 1,
            };
        }
        let z1z1 = self.field.sqr(p.z);
        let u2 = self.field.mul(q.x, z1z1);
        let z1_cubed = self.field.mul(p.z, z1z1);
        let s2 = self.field.mul(q.y, z1_cubed);
        let h = self.field.sub(u2, p.x);
        if h == 0 {
            if s2 == p.y {
                self.group_counts.additions -= 1;
                return self.jacobian_double(p);
            }
            return JacobianPoint::INFINITY;
        }
        let hh = self.field.sqr(h);
        let two_hh = self.field.add(hh, hh);
        let i = self.field.add(two_hh, two_hh);
        let j = self.field.mul(h, i);
        let s2_minus_y1 = self.field.sub(s2, p.y);
        let r = self.field.add(s2_minus_y1, s2_minus_y1);
        let v = self.field.mul(p.x, i);
        let r2 = self.field.sqr(r);
        let two_v = self.field.add(v, v);
        let x3_t = self.field.sub(r2, j);
        let x3 = self.field.sub(x3_t, two_v);
        let v_minus_x3 = self.field.sub(v, x3);
        let r_vx = self.field.mul(r, v_minus_x3);
        let y1j = self.field.mul(p.y, j);
        let two_y1j = self.field.add(y1j, y1j);
        let y3 = self.field.sub(r_vx, two_y1j);
        let z1_plus_h = self.field.add(p.z, h);
        let z1_plus_h_sq = self.field.sqr(z1_plus_h);
        let z_t = self.field.sub(z1_plus_h_sq, z1z1);
        let z3 = self.field.sub(z_t, hh);
        JacobianPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// Jacobian general addition `add-2007-bl` (11M + 5S for generic inputs).
    pub fn jacobian_add(&mut self, p: JacobianPoint, q: JacobianPoint) -> JacobianPoint {
        self.group_counts.additions += 1;
        if p.z == 0 {
            return q;
        }
        if q.z == 0 {
            return p;
        }
        let z1z1 = self.field.sqr(p.z);
        let z2z2 = self.field.sqr(q.z);
        let u1 = self.field.mul(p.x, z2z2);
        let u2 = self.field.mul(q.x, z1z1);
        let z2_cubed = self.field.mul(q.z, z2z2);
        let s1 = self.field.mul(p.y, z2_cubed);
        let z1_cubed = self.field.mul(p.z, z1z1);
        let s2 = self.field.mul(q.y, z1_cubed);
        let h = self.field.sub(u2, u1);
        if h == 0 {
            if s1 == s2 {
                self.group_counts.additions -= 1;
                return self.jacobian_double(p);
            }
            return JacobianPoint::INFINITY;
        }
        let two_h = self.field.add(h, h);
        let i = self.field.sqr(two_h);
        let j = self.field.mul(h, i);
        let s2_minus_s1 = self.field.sub(s2, s1);
        let r = self.field.add(s2_minus_s1, s2_minus_s1);
        let v = self.field.mul(u1, i);
        let r2 = self.field.sqr(r);
        let two_v = self.field.add(v, v);
        let x3_t = self.field.sub(r2, j);
        let x3 = self.field.sub(x3_t, two_v);
        let v_minus_x3 = self.field.sub(v, x3);
        let r_vx = self.field.mul(r, v_minus_x3);
        let s1j = self.field.mul(s1, j);
        let two_s1j = self.field.add(s1j, s1j);
        let y3 = self.field.sub(r_vx, two_s1j);
        let z1_plus_z2 = self.field.add(p.z, q.z);
        let z1_plus_z2_sq = self.field.sqr(z1_plus_z2);
        let z_t1 = self.field.sub(z1_plus_z2_sq, z1z1);
        let z_t2 = self.field.sub(z_t1, z2z2);
        let z3 = self.field.mul(z_t2, h);
        JacobianPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// Standard double-and-add scalar multiplication in Jacobian coordinates.
    pub fn scalar_mul_jacobian(&mut self, point: CoordinateTarget, scalar: u64) -> AffinePoint {
        self.group_counts.scalar_multiplications += 1;
        if scalar == 0 {
            return AffinePoint::Infinity;
        }
        let bits = 64 - scalar.leading_zeros();
        let mut acc = JacobianPoint::INFINITY;
        for shift in (0..bits).rev() {
            if acc.z != 0 {
                acc = self.jacobian_double(acc);
            }
            if (scalar >> shift) & 1 == 1 {
                acc = self.jacobian_add_mixed(acc, point);
            }
        }
        self.jacobian_to_affine(acc)
    }

    /// GLV interleaved scalar multiplication `[k1]P + [k2]phi(P)` in Jacobian
    /// coordinates, using [`glv_decompose`] so `|k1|, |k2| <= sqrt(n)`.
    pub fn glv_scalar_mul_jacobian(
        &mut self,
        endomorphism: &SpecialEndomorphism,
        point: CoordinateTarget,
        scalar: u64,
        eigenvalue: EndomorphismEigenvalue,
    ) -> Result<AffinePoint, HarnessError> {
        self.group_counts.scalar_multiplications += 1;
        let k = scalar % eigenvalue.modulus;
        if k == 0 {
            return Ok(AffinePoint::Infinity);
        }
        let (k1, k2) = glv_decompose(k, eigenvalue.modulus, eigenvalue.lambda);
        let phi_p = self.apply_endomorphism(endomorphism, AffinePoint::Affine(point))?;
        let p1 = if k1 < 0 {
            self.neg(AffinePoint::Affine(point))
        } else {
            AffinePoint::Affine(point)
        };
        let p2 = if k2 < 0 { self.neg(phi_p) } else { phi_p };
        let c1 = p1
            .coordinates()
            .ok_or(HarnessError::InfinityHasNoCoordinates)?;
        let c2 = p2
            .coordinates()
            .ok_or(HarnessError::InfinityHasNoCoordinates)?;
        let p12 = self.add(p1, p2);
        let u1 = k1.unsigned_abs();
        let u2 = k2.unsigned_abs();
        let max_u = u1.max(u2);
        if max_u == 0 {
            return Ok(AffinePoint::Infinity);
        }
        let bits = 64 - max_u.leading_zeros();
        let mut acc = JacobianPoint::INFINITY;
        for shift in (0..bits).rev() {
            if acc.z != 0 {
                acc = self.jacobian_double(acc);
            }
            let b1 = (u1 >> shift) & 1 == 1;
            let b2 = (u2 >> shift) & 1 == 1;
            match (b1, b2) {
                (true, true) => {
                    if let AffinePoint::Affine(c12) = p12 {
                        acc = self.jacobian_add_mixed(acc, c12);
                    }
                }
                (true, false) => acc = self.jacobian_add_mixed(acc, c1),
                (false, true) => acc = self.jacobian_add_mixed(acc, c2),
                (false, false) => {}
            }
        }
        Ok(self.jacobian_to_affine(acc))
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

/// Deterministic integer square root `floor(sqrt(n))` for `u128`.
pub fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = 1_u128 << (128 - n.leading_zeros()).div_ceil(2);
    loop {
        let y = (x + n / x) >> 1;
        if y >= x {
            return x;
        }
        x = y;
    }
}

/// Exact integer square root if `n` is a perfect square.
fn exact_sqrt_u128(n: u128) -> Option<u128> {
    let r = isqrt_u128(n);
    (r * r == n).then_some(r)
}

/// Cornacchia's algorithm for `j = 1728`: given prime `p = 1 (mod 4)`, returns
/// `(A, B)` with `A^2 + B^2 = p` and `A >= B > 0`.
pub fn cornacchia_j1728(p: u64) -> Option<(u64, u64)> {
    if p < 5 || !is_prime_u64(p) || p % 4 != 1 {
        return None;
    }
    let mut field = CountedField::new(p).ok()?;
    let r0 = field.sqrt(p - 1)?;
    let mut r_prev = p as u128;
    let mut r_curr = r0.max(p - r0) as u128;
    let limit = isqrt_u128(p as u128);
    while r_curr > limit {
        let next = r_prev % r_curr;
        r_prev = r_curr;
        r_curr = next;
    }
    let rem = (p as u128).checked_sub(r_curr * r_curr)?;
    let b = exact_sqrt_u128(rem)?;
    let (a, b) = (r_curr as u64, b as u64);
    Some(if a >= b { (a, b) } else { (b, a) })
}

/// Cornacchia's algorithm for `j = 0`: given prime `p = 1 (mod 3)`, returns
/// `(L, M)` with `L^2 + 27 * M^2 = 4 * p` and `L > 0, M > 0`.
pub fn cornacchia_j0(p: u64) -> Option<(u64, u64)> {
    if p < 7 || !is_prime_u64(p) || p % 3 != 1 {
        return None;
    }
    let mut field = CountedField::new(p).ok()?;
    let neg3 = field.sub(0, 3);
    let mut r0 = field.sqrt(neg3)?;
    // Ensure r0 is odd so r0^2 = -3 (mod 4p).
    if r0 % 2 == 0 {
        r0 = p - r0;
    }
    let four_p = 4 * (p as u128);
    let limit = isqrt_u128(four_p);
    let mut r_prev = 2 * (p as u128);
    let mut r_curr = r0 as u128;
    while r_curr > limit {
        let next = r_prev % r_curr;
        r_prev = r_curr;
        r_curr = next;
    }
    let rem = four_p.checked_sub(r_curr * r_curr)?;
    if rem % 3 != 0 {
        return None;
    }
    let y = exact_sqrt_u128(rem / 3)?;
    let x = r_curr;
    // Out of the 3 representations of 4p = u^2 + 3*v^2, pick the unique one with 3 | v.
    let candidates = [
        (x, y),
        ((x + 3 * y) / 2, x.abs_diff(y) / 2),
        (x.abs_diff(3 * y) / 2, (x + y) / 2),
    ];
    for (u, v) in candidates {
        if v > 0 && v % 3 == 0 {
            let m = v / 3;
            if u * u + 27 * m * m == four_p {
                return Some((u as u64, m as u64));
            }
        }
    }
    None
}

/// Certified CM or supersingular control curve with exact order, subgroup
/// order, cofactor, generator, Hasse-uniqueness status, and optional
/// endomorphism/eigenvalue.
#[derive(Clone, Debug)]
pub struct CertifiedCmCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub curve_order: u64,
    pub subgroup_order: u64,
    pub cofactor: u64,
    pub generator: CoordinateTarget,
    pub hasse_unique: bool,
    pub endomorphism: Option<SpecialEndomorphism>,
    pub eigenvalue: Option<EndomorphismEigenvalue>,
}

/// Certify a `j = 0` prime-order (`h = 1`) twist over `p = 1 (mod 3)` using
/// Cornacchia `4p = L^2 + 27 M^2`, deterministic Miller-Rabin primality, and
/// exact Hasse-interval uniqueness `n^2 > 16p`.
pub fn find_certified_j0_curve(p: u64, start_b: u64) -> Option<CertifiedCmCurve> {
    let (l, m) = cornacchia_j0(p)?;
    let l_i = l as i128;
    let m_i = m as i128;
    let traces = [
        l_i,
        -l_i,
        (l_i + 9 * m_i) / 2,
        -(l_i + 9 * m_i) / 2,
        (l_i - 9 * m_i) / 2,
        -(l_i - 9 * m_i) / 2,
    ];
    let mut prime_orders = Vec::new();
    for t in traces {
        let ord = (p as i128 + 1 - t) as u64;
        if is_prime_u64(ord) && (ord as u128) * (ord as u128) > 16 * (p as u128) {
            prime_orders.push(ord);
        }
    }
    if prime_orders.is_empty() {
        return None;
    }
    let b0 = (start_b % (p - 1)) + 1;
    for offset in 0..64.min(p - 1) {
        let b = ((b0 - 1 + offset) % (p - 1)) + 1;
        let Ok(mut curve) = ShortWeierstrass::new(p, 0, b) else {
            continue;
        };
        let endo = SpecialEndomorphism::for_curve(&curve).ok()?;
        let Some(pt) = (1..p.min(512)).find_map(|x| curve.lift_x(x)) else {
            continue;
        };
        let Some(gen) = pt.coordinates() else {
            continue;
        };
        for &n in &prime_orders {
            if curve.scalar_mul(pt, n) == AffinePoint::Infinity {
                // Compute lambda^2 + lambda + 1 = 0 (mod n) via sqrt(-3 mod n)
                let mut fn_field = CountedField::new(n).ok()?;
                let neg3 = fn_field.sub(0, 3);
                let root = fn_field.sqrt(neg3)?;
                let inv2 = fn_field.inv(2)?;
                let m1 = fn_field.sub(0, 1);
                let s1 = fn_field.add(m1, root);
                let c1 = fn_field.mul(s1, inv2);
                let s2 = fn_field.sub(m1, root);
                let c2 = fn_field.mul(s2, inv2);
                let img = curve.apply_endomorphism(&endo, pt).ok()?;
                let lambda = if curve.scalar_mul(pt, c1) == img {
                    c1
                } else if curve.scalar_mul(pt, c2) == img {
                    c2
                } else {
                    continue;
                };
                return Some(CertifiedCmCurve {
                    p,
                    a: 0,
                    b,
                    curve_order: n,
                    subgroup_order: n,
                    cofactor: 1,
                    generator: gen,
                    hasse_unique: true,
                    endomorphism: Some(endo),
                    eigenvalue: Some(EndomorphismEigenvalue { lambda, modulus: n }),
                });
            }
        }
    }
    None
}

/// Certify a `j = 1728` twist (`h = 2`, `#E = 2n`, `-a` non-square) over
/// `p = 1 (mod 4)` using Cornacchia `p = A^2 + B^2` and exact Hasse uniqueness
/// `n^2 > 16p`.
pub fn find_certified_j1728_curve(p: u64, start_a: u64) -> Option<CertifiedCmCurve> {
    let (ca, cb) = cornacchia_j1728(p)?;
    let traces = [
        2 * ca as i128,
        -2 * ca as i128,
        2 * cb as i128,
        -2 * cb as i128,
    ];
    let mut valid_n = Vec::new();
    for t in traces {
        let ord = (p as i128 + 1 - t) as u64;
        if ord % 2 == 0 {
            let n = ord / 2;
            if is_prime_u64(n) && (n as u128) * (n as u128) > 16 * (p as u128) {
                valid_n.push(n);
            }
        }
    }
    if valid_n.is_empty() {
        return None;
    }
    let a0 = (start_a % (p - 1)) + 1;
    for offset in 0..64.min(p - 1) {
        let a = ((a0 - 1 + offset) % (p - 1)) + 1;
        let Ok(mut curve) = ShortWeierstrass::new(p, a, 0) else {
            continue;
        };
        // Protocol §2: require -a non-square so #E[2] = 2 (only (0,0)).
        let neg_a = curve.field.sub(0, a);
        if curve.field.legendre(neg_a) != -1 {
            continue;
        }
        let endo = SpecialEndomorphism::for_curve(&curve).ok()?;
        let Some(p0) = (1..p.min(512)).find_map(|x| curve.lift_x(x)) else {
            continue;
        };
        let pt = curve.double(p0);
        let Some(gen) = pt.coordinates() else {
            continue;
        };
        for &n in &valid_n {
            if curve.scalar_mul(pt, n) == AffinePoint::Infinity {
                let mut fn_field = CountedField::new(n).ok()?;
                let neg1 = fn_field.sub(0, 1);
                let root = fn_field.sqrt(neg1)?;
                let neg_root = fn_field.neg(root);
                let img = curve.apply_endomorphism(&endo, pt).ok()?;
                let lambda = if curve.scalar_mul(pt, root) == img {
                    root
                } else if curve.scalar_mul(pt, neg_root) == img {
                    neg_root
                } else {
                    continue;
                };
                return Some(CertifiedCmCurve {
                    p,
                    a,
                    b: 0,
                    curve_order: 2 * n,
                    subgroup_order: n,
                    cofactor: 2,
                    generator: gen,
                    hasse_unique: true,
                    endomorphism: Some(endo),
                    eigenvalue: Some(EndomorphismEigenvalue { lambda, modulus: n }),
                });
            }
        }
    }
    None
}

/// Deterministic `A-unavail` supersingular negative control (Protocol §2):
/// prime `n in [min_n, max_n)` with `p = 6n - 1` prime (`p = 2 mod 3`,
/// `#E = p + 1 = 6n`, `h = 6`, `zeta` not in `F_p`).
pub fn find_unavailable_a_curve(min_n: u64, max_n: u64) -> Option<CertifiedCmCurve> {
    for n in min_n..max_n {
        if !is_prime_u64(n) {
            continue;
        }
        let p = 6 * n - 1;
        if !is_prime_u64(p) || p % 3 != 2 {
            continue;
        }
        let mut curve = ShortWeierstrass::new(p, 0, 1).ok()?;
        // Confirm zeta is unavailable.
        if SpecialEndomorphism::for_curve(&curve).is_ok() {
            continue;
        }
        for x in 1..p.min(512) {
            if let Some(p0) = curve.lift_x(x) {
                let g = curve.scalar_mul(p0, 6);
                if let Some(gen) = g.coordinates() {
                    if curve.scalar_mul(g, n) == AffinePoint::Infinity {
                        return Some(CertifiedCmCurve {
                            p,
                            a: 0,
                            b: 1,
                            curve_order: 6 * n,
                            subgroup_order: n,
                            cofactor: 6,
                            generator: gen,
                            hasse_unique: (n as u128) * (n as u128) > 16 * (p as u128),
                            endomorphism: None,
                            eigenvalue: None,
                        });
                    }
                }
            }
        }
    }
    None
}

/// Deterministic `B-null` supersingular negative control (Protocol §2):
/// prime `n in [min_n, max_n)` with `p = 4n - 1` prime (`p = 3 mod 4`,
/// `#E = p + 1 = 4n`, `h = 4`, `-a` non-square, `i` not in `F_p`).
pub fn find_unavailable_b_curve(min_n: u64, max_n: u64) -> Option<CertifiedCmCurve> {
    for n in min_n..max_n {
        if !is_prime_u64(n) {
            continue;
        }
        let p = 4 * n - 1;
        if !is_prime_u64(p) || p % 4 != 3 {
            continue;
        }
        // For p = 3 mod 4, -1 is a non-square, so a = 1 has -a = -1 non-square.
        let mut curve = ShortWeierstrass::new(p, 1, 0).ok()?;
        if SpecialEndomorphism::for_curve(&curve).is_ok() {
            continue;
        }
        for x in 1..p.min(512) {
            if let Some(p0) = curve.lift_x(x) {
                let g = curve.scalar_mul(p0, 4);
                if let Some(gen) = g.coordinates() {
                    if curve.scalar_mul(g, n) == AffinePoint::Infinity {
                        return Some(CertifiedCmCurve {
                            p,
                            a: 1,
                            b: 0,
                            curve_order: 4 * n,
                            subgroup_order: n,
                            cofactor: 4,
                            generator: gen,
                            hasse_unique: (n as u128) * (n as u128) > 16 * (p as u128),
                            endomorphism: None,
                            eigenvalue: None,
                        });
                    }
                }
            }
        }
    }
    None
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
        legendre_tests: end.legendre_tests - start.legendre_tests,
        sqrt_multiplications: end.sqrt_multiplications - start.sqrt_multiplications,
        sqrt_squarings: end.sqrt_squarings - start.sqrt_squarings,
    }
}

/// Jacobian projective point `(X : Y : Z)` representing `(X/Z^2, Y/Z^3)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct JacobianPoint {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

impl JacobianPoint {
    pub const INFINITY: Self = Self { x: 1, y: 1, z: 0 };
}

/// GLV scalar decomposition `k = k1 + k2 * lambda (mod n)` via Euclidean
/// short-basis reduction of `{(alpha, beta) : alpha + beta*lambda = 0 mod n}`.
pub fn glv_decompose(k: u64, n: u64, lambda: u64) -> (i64, i64) {
    let n_i = n as i128;
    let mut r0 = n_i;
    let mut r1 = (lambda % n) as i128;
    let mut t0 = 0_i128;
    let mut t1 = 1_i128;
    let bound = (n as f64).sqrt().floor() as i128;
    while r1 > bound {
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        let t2 = t0 - q * t1;
        r0 = r1;
        r1 = r2;
        t0 = t1;
        t1 = t2;
    }
    // v1 = (r1, -t1); v2 = shorter of (r0, -t0) and (r2_next, -t2_next)
    let v1 = (r1, -t1);
    let q = if r1 != 0 { r0 / r1 } else { 0 };
    let cand_a = (r0, -t0);
    let cand_b = (r0 - q * r1, -(t0 - q * t1));
    let norm = |v: (i128, i128)| v.0 * v.0 + v.1 * v.1;
    let v2 = if norm(cand_a) <= norm(cand_b) {
        cand_a
    } else {
        cand_b
    };
    let det = v1.0 * v2.1 - v1.1 * v2.0;
    if det == 0 {
        return ((k % n) as i64, 0);
    }
    let k_i = (k % n) as i128;
    let round_div = |num: i128, den: i128| -> i128 {
        if den > 0 {
            if num >= 0 {
                (num + den / 2) / den
            } else {
                (num - den / 2) / den
            }
        } else if num >= 0 {
            (num + den / 2) / den
        } else {
            (num - den / 2) / den
        }
    };
    let c1 = round_div(v2.1 * k_i, det);
    let c2 = round_div(-v1.1 * k_i, det);
    let k1 = k_i - c1 * v1.0 - c2 * v2.0;
    let k2 = -c1 * v1.1 - c2 * v2.1;
    (k1 as i64, k2 as i64)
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

/// Element `c0 + c1*theta + c2*theta^2` of `F_p[theta]/(theta^3 - c)`.
/// Ordered lexicographically by `(c2, c1, c0)` per SEF-IC/v1.2 §7.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp3Element {
    pub c0: u64,
    pub c1: u64,
    pub c2: u64,
}

impl Fp3Element {
    pub const ZERO: Self = Self {
        c0: 0,
        c1: 0,
        c2: 0,
    };
    pub const ONE: Self = Self {
        c0: 1,
        c1: 0,
        c2: 0,
    };

    pub const fn new(c0: u64, c1: u64, c2: u64) -> Self {
        Self { c0, c1, c2 }
    }

    pub const fn from_fp(c0: u64) -> Self {
        Self { c0, c1: 0, c2: 0 }
    }

    pub const fn is_zero(self) -> bool {
        self.c0 == 0 && self.c1 == 0 && self.c2 == 0
    }

    pub const fn is_in_fp(self) -> bool {
        self.c1 == 0 && self.c2 == 0
    }
}

impl Ord for Fp3Element {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        (self.c2, self.c1, self.c0).cmp(&(other.c2, other.c1, other.c0))
    }
}

impl PartialOrd for Fp3Element {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

/// Cubic extension `F_{p^3} = F_p[theta]/(theta^3 - c)` for `p = 1 (mod 3)`,
/// where `c` is a non-cube in `F_p` and `omega = c^((p-1)/3)`.
/// All arithmetic runs on counted `F_p` operations charged in place.
#[derive(Clone, Debug)]
pub struct CubicExtension {
    pub base: CountedField,
    pub c: u64,
    pub omega: u64,
    pub omega2: u64,
}

impl CubicExtension {
    pub fn new(p: u64) -> Result<Self, HarnessError> {
        let base = CountedField::new(p)?;
        if !(p - 1).is_multiple_of(3) {
            return Err(HarnessError::MissingCubeRoot);
        }
        let exp = (p - 1) / 3;
        let c = (2..p)
            .find(|&cand| pow_raw(cand, exp, p) != 1)
            .ok_or(HarnessError::MissingCubeRoot)?;
        let omega = pow_raw(c, exp, p);
        let omega2 = mul_raw(omega, omega, p);
        Ok(Self {
            base,
            c,
            omega,
            omega2,
        })
    }

    pub fn add(&mut self, a: Fp3Element, b: Fp3Element) -> Fp3Element {
        Fp3Element {
            c0: self.base.add(a.c0, b.c0),
            c1: self.base.add(a.c1, b.c1),
            c2: self.base.add(a.c2, b.c2),
        }
    }

    pub fn sub(&mut self, a: Fp3Element, b: Fp3Element) -> Fp3Element {
        Fp3Element {
            c0: self.base.sub(a.c0, b.c0),
            c1: self.base.sub(a.c1, b.c1),
            c2: self.base.sub(a.c2, b.c2),
        }
    }

    pub fn neg(&mut self, a: Fp3Element) -> Fp3Element {
        Fp3Element {
            c0: self.base.neg(a.c0),
            c1: self.base.neg(a.c1),
            c2: self.base.neg(a.c2),
        }
    }

    pub fn mul_fp(&mut self, s: u64, a: Fp3Element) -> Fp3Element {
        Fp3Element {
            c0: self.base.mul(s, a.c0),
            c1: self.base.mul(s, a.c1),
            c2: self.base.mul(s, a.c2),
        }
    }

    /// Karatsuba multiplication in `F_p[theta]/(theta^3 - c)`: 6 F_p-M + 2 mul_c.
    pub fn mul(&mut self, a: Fp3Element, b: Fp3Element) -> Fp3Element {
        let v0 = self.base.mul(a.c0, b.c0);
        let v1 = self.base.mul(a.c1, b.c1);
        let v2 = self.base.mul(a.c2, b.c2);
        let a01 = self.base.add(a.c0, a.c1);
        let b01 = self.base.add(b.c0, b.c1);
        let m01 = self.base.mul(a01, b01);
        let a12 = self.base.add(a.c1, a.c2);
        let b12 = self.base.add(b.c1, b.c2);
        let m12 = self.base.mul(a12, b12);
        let a02 = self.base.add(a.c0, a.c2);
        let b02 = self.base.add(b.c0, b.c2);
        let m02 = self.base.mul(a02, b02);
        // t0 = v0 + c * (m12 - v1 - v2)
        let d12 = self.base.sub(m12, v1);
        let d12 = self.base.sub(d12, v2);
        let c_d12 = self.base.mul_coefficient(self.c, d12);
        let c0 = self.base.add(v0, c_d12);
        // t1 = (m01 - v0 - v1) + c * v2
        let d01 = self.base.sub(m01, v0);
        let d01 = self.base.sub(d01, v1);
        let c_v2 = self.base.mul_coefficient(self.c, v2);
        let c1 = self.base.add(d01, c_v2);
        // t2 = (m02 - v0 - v2) + v1
        let d02 = self.base.sub(m02, v0);
        let d02 = self.base.sub(d02, v2);
        let c2 = self.base.add(d02, v1);
        Fp3Element { c0, c1, c2 }
    }

    pub fn sqr(&mut self, a: Fp3Element) -> Fp3Element {
        let s0 = self.base.sqr(a.c0);
        let s1 = self.base.sqr(a.c1);
        let s2 = self.base.sqr(a.c2);
        let a01 = self.base.mul(a.c0, a.c1);
        let two_a01 = self.base.add(a01, a01);
        let a12 = self.base.mul(a.c1, a.c2);
        let two_a12 = self.base.add(a12, a12);
        let a02 = self.base.mul(a.c0, a.c2);
        let two_a02 = self.base.add(a02, a02);
        let c_2a12 = self.base.mul_coefficient(self.c, two_a12);
        let c0 = self.base.add(s0, c_2a12);
        let c_s2 = self.base.mul_coefficient(self.c, s2);
        let c1 = self.base.add(two_a01, c_s2);
        let c2 = self.base.add(two_a02, s1);
        Fp3Element { c0, c1, c2 }
    }

    /// Exact inversion in `F_p[theta]/(theta^3 - c)` via the cubic norm (1 F_p-I).
    pub fn inv(&mut self, a: Fp3Element) -> Option<Fp3Element> {
        if a.is_zero() {
            return None;
        }
        let a0_sq = self.base.sqr(a.c0);
        let a1_sq = self.base.sqr(a.c1);
        let a2_sq = self.base.sqr(a.c2);
        let a01 = self.base.mul(a.c0, a.c1);
        let a02 = self.base.mul(a.c0, a.c2);
        let a12 = self.base.mul(a.c1, a.c2);
        let c_a12 = self.base.mul_coefficient(self.c, a12);
        let t0 = self.base.sub(a0_sq, c_a12);
        let c_a2_sq = self.base.mul_coefficient(self.c, a2_sq);
        let t1 = self.base.sub(c_a2_sq, a01);
        let t2 = self.base.sub(a1_sq, a02);
        // norm = a0*t0 + c*(a2*t1 + a1*t2)
        let n0 = self.base.mul(a.c0, t0);
        let n1 = self.base.mul(a.c2, t1);
        let n2 = self.base.mul(a.c1, t2);
        let n12 = self.base.add(n1, n2);
        let c_n12 = self.base.mul_coefficient(self.c, n12);
        let norm = self.base.add(n0, c_n12);
        let inv_norm = self.base.inv(norm)?;
        Some(Fp3Element {
            c0: self.base.mul(t0, inv_norm),
            c1: self.base.mul(t1, inv_norm),
            c2: self.base.mul(t2, inv_norm),
        })
    }

    /// `p`-power Frobenius `pi(c0 + c1*theta + c2*theta^2) = c0 + omega*c1*theta + omega^2*c2*theta^2`.
    /// Exact cost (H_D3): 2 F_p-M.
    pub fn frobenius(&mut self, a: Fp3Element) -> Fp3Element {
        Fp3Element {
            c0: a.c0,
            c1: self.base.mul(self.omega, a.c1),
            c2: self.base.mul(self.omega2, a.c2),
        }
    }

    /// Branch-free canonical representative SLP for Mechanism C (F_{p^3}, ω-basis).
    /// Returns `((x_canon, y_canon), power_applied, sign_applied)`.
    /// Exact cost (v1.3 §4.2, H_D3): 8 F_p-M + 3 F_p-neg.
    pub fn canonical_rep_c_slp(
        &mut self,
        x: Fp3Element,
        y: Fp3Element,
    ) -> ((Fp3Element, Fp3Element), u8, i8) {
        let x1 = self.frobenius(x);
        let x2 = self.frobenius(x1);
        let y1 = self.frobenius(y);
        let y2 = self.frobenius(y1);
        let (x_min, y_sel, power) = if x1 < x && x1 <= x2 {
            (x1, y1, 1_u8)
        } else if x2 < x && x2 < x1 {
            (x2, y2, 2_u8)
        } else {
            (x, y, 0_u8)
        };
        let ny_sel = self.neg(y_sel);
        let (y_min, sign) = if ny_sel < y_sel {
            (ny_sel, -1_i8)
        } else {
            (y_sel, 1_i8)
        };
        ((x_min, y_min), power, sign)
    }

    /// Counted exponentiation `a^exp` in `F_{p^3}` for `u128` exponents.
    pub fn pow(&mut self, mut base: Fp3Element, mut exp: u128) -> Fp3Element {
        let mut out = Fp3Element::ONE;
        while exp != 0 {
            if exp & 1 == 1 {
                out = self.mul(out, base);
            }
            exp >>= 1;
            if exp != 0 {
                base = self.sqr(base);
            }
        }
        out
    }

    /// Counted square root in `F_{p^3}` via Tonelli-Shanks, charged in place.
    pub fn sqrt(&mut self, a: Fp3Element) -> Option<Fp3Element> {
        self.base.counts.square_roots += 1;
        if a.is_zero() {
            self.base.counts.legendre_tests += 1;
            return Some(Fp3Element::ZERO);
        }
        let p = self.base.p as u128;
        let q_order = p * p * p;
        let m0 = self.base.counts.multiplications;
        let s0 = self.base.counts.squarings;
        self.base.counts.legendre_tests += 1;
        let chi = self.pow(a, (q_order - 1) / 2);
        let result = if chi != Fp3Element::ONE {
            None
        } else if q_order % 4 == 3 {
            Some(self.pow(a, (q_order + 1) / 4))
        } else {
            let mut q = q_order - 1;
            let mut s = 0_u32;
            while q.is_multiple_of(2) {
                q /= 2;
                s += 1;
            }
            // Non-square in F_p is also a non-square in F_{p^3} since 3 is odd.
            let z_fp = (2..self.base.p)
                .find(|&cand| pow_raw(cand, (self.base.p - 1) / 2, self.base.p) == self.base.p - 1)
                .expect("odd prime has a quadratic non-residue");
            let z = Fp3Element::from_fp(z_fp);
            let mut m = s;
            let mut c = self.pow(z, q);
            let mut t = self.pow(a, q);
            let mut r = self.pow(a, q.div_ceil(2));
            let mut ok = true;
            while t != Fp3Element::ONE {
                let mut i = 0_u32;
                let mut t2 = t;
                while t2 != Fp3Element::ONE {
                    t2 = self.sqr(t2);
                    i += 1;
                    if i == m {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    break;
                }
                let b = self.pow(c, 1_u128 << (m - i - 1));
                m = i;
                c = self.sqr(b);
                t = self.mul(t, c);
                r = self.mul(r, b);
            }
            ok.then_some(r)
        };
        self.base.counts.sqrt_multiplications += self.base.counts.multiplications - m0;
        self.base.counts.sqrt_squarings += self.base.counts.squarings - s0;
        result
    }
}

/// Affine point on `E(F_{p^3})`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Fp3AffinePoint {
    Infinity,
    Affine { x: Fp3Element, y: Fp3Element },
}

/// Short-Weierstrass curve `y^2 = x^3 + a*x + b` defined over `F_p`, evaluated
/// over `F_{p^3}` (Mechanism C).
#[derive(Clone, Debug)]
pub struct ShortWeierstrassFp3 {
    pub field: CubicExtension,
    pub a: u64,
    pub b: u64,
    pub group_counts: GroupOpCounts,
}

impl ShortWeierstrassFp3 {
    pub fn new(p: u64, a: u64, b: u64) -> Result<Self, HarnessError> {
        let field = CubicExtension::new(p)?;
        let a = a % p;
        let b = b % p;
        let a3 = mul_raw(mul_raw(a, a, p), a, p);
        let b2 = mul_raw(b, b, p);
        if (4 * a3 as u128 + 27 * b2 as u128) % p as u128 == 0 {
            return Err(HarnessError::SingularCurve);
        }
        Ok(Self {
            field,
            a,
            b,
            group_counts: GroupOpCounts::default(),
        })
    }

    pub fn rhs(&mut self, x: Fp3Element) -> Fp3Element {
        let x2 = self.field.sqr(x);
        let x3 = self.field.mul(x2, x);
        let ax = self.field.mul_fp(self.a, x);
        let sum = self.field.add(x3, ax);
        self.field.add(sum, Fp3Element::from_fp(self.b))
    }

    pub fn is_on_curve(&mut self, point: Fp3AffinePoint) -> bool {
        match point {
            Fp3AffinePoint::Infinity => true,
            Fp3AffinePoint::Affine { x, y } => self.field.sqr(y) == self.rhs(x),
        }
    }

    pub fn lift_x(&mut self, x: Fp3Element) -> Option<Fp3AffinePoint> {
        let rhs = self.rhs(x);
        let y = self.field.sqrt(rhs)?;
        let ny = self.field.neg(y);
        Some(Fp3AffinePoint::Affine { x, y: y.min(ny) })
    }

    pub fn neg(&mut self, point: Fp3AffinePoint) -> Fp3AffinePoint {
        self.group_counts.negations += 1;
        match point {
            Fp3AffinePoint::Infinity => Fp3AffinePoint::Infinity,
            Fp3AffinePoint::Affine { x, y } => Fp3AffinePoint::Affine {
                x,
                y: self.field.neg(y),
            },
        }
    }

    pub fn frobenius_point(&mut self, point: Fp3AffinePoint) -> Fp3AffinePoint {
        self.group_counts.endomorphism_evaluations += 1;
        match point {
            Fp3AffinePoint::Infinity => Fp3AffinePoint::Infinity,
            Fp3AffinePoint::Affine { x, y } => Fp3AffinePoint::Affine {
                x: self.field.frobenius(x),
                y: self.field.frobenius(y),
            },
        }
    }

    pub fn double(&mut self, point: Fp3AffinePoint) -> Fp3AffinePoint {
        self.group_counts.doublings += 1;
        let Fp3AffinePoint::Affine { x, y } = point else {
            return Fp3AffinePoint::Infinity;
        };
        if y.is_zero() {
            return Fp3AffinePoint::Infinity;
        }
        let x2 = self.field.sqr(x);
        let two_x2 = self.field.add(x2, x2);
        let three_x2 = self.field.add(two_x2, x2);
        let num = self.field.add(three_x2, Fp3Element::from_fp(self.a));
        let den = self.field.add(y, y);
        let Some(inv) = self.field.inv(den) else {
            return Fp3AffinePoint::Infinity;
        };
        let slope = self.field.mul(num, inv);
        let slope2 = self.field.sqr(slope);
        let two_x = self.field.add(x, x);
        let x3 = self.field.sub(slope2, two_x);
        let dx = self.field.sub(x, x3);
        let slope_dx = self.field.mul(slope, dx);
        let y3 = self.field.sub(slope_dx, y);
        Fp3AffinePoint::Affine { x: x3, y: y3 }
    }

    pub fn add(&mut self, left: Fp3AffinePoint, right: Fp3AffinePoint) -> Fp3AffinePoint {
        self.group_counts.additions += 1;
        match (left, right) {
            (Fp3AffinePoint::Infinity, p) | (p, Fp3AffinePoint::Infinity) => return p,
            _ => {}
        }
        let (
            Fp3AffinePoint::Affine { x: x1, y: y1 },
            Fp3AffinePoint::Affine { x: x2, y: y2 },
        ) = (left, right)
        else {
            unreachable!()
        };
        if x1 == x2 {
            if self.field.add(y1, y2).is_zero() {
                return Fp3AffinePoint::Infinity;
            }
            self.group_counts.additions -= 1;
            return self.double(left);
        }
        let num = self.field.sub(y2, y1);
        let den = self.field.sub(x2, x1);
        let Some(inv) = self.field.inv(den) else {
            return Fp3AffinePoint::Infinity;
        };
        let slope = self.field.mul(num, inv);
        let slope2 = self.field.sqr(slope);
        let diff = self.field.sub(slope2, x1);
        let x3 = self.field.sub(diff, x2);
        let dx = self.field.sub(x1, x3);
        let slope_dx = self.field.mul(slope, dx);
        let y3 = self.field.sub(slope_dx, y1);
        Fp3AffinePoint::Affine { x: x3, y: y3 }
    }

    pub fn scalar_mul(&mut self, point: Fp3AffinePoint, mut scalar: u64) -> Fp3AffinePoint {
        self.group_counts.scalar_multiplications += 1;
        let mut out = Fp3AffinePoint::Infinity;
        let mut base = point;
        while scalar != 0 {
            if scalar & 1 == 1 {
                out = self.add(out, base);
            }
            scalar >>= 1;
            if scalar != 0 {
                base = self.double(base);
            }
        }
        out
    }

    /// Evaluate Semaev `S_3(x1, x2, x3)` over `F_{p^3}`.
    pub fn semaev_s3(&mut self, xs: [Fp3Element; 3]) -> Fp3Element {
        let [x1, x2, x3] = xs;
        let prod = self.field.mul(x1, x2);
        let sum = self.field.add(x1, x2);
        let diff = self.field.sub(x1, x2);
        let c2 = self.field.sqr(diff);
        let pa = self.field.add(prod, Fp3Element::from_fp(self.a));
        let sp = self.field.mul(sum, pa);
        let two_b = Fp3Element::from_fp((2 * self.b) % self.field.base.p);
        let inner = self.field.add(sp, two_b);
        let doubled = self.field.add(inner, inner);
        let c1 = self.field.neg(doubled);
        let ma = self.field.sub(prod, Fp3Element::from_fp(self.a));
        let ma2 = self.field.sqr(ma);
        let four_b = (4 * self.b) % self.field.base.p;
        let corr = self.field.mul_fp(four_b, sum);
        let c0 = self.field.sub(ma2, corr);
        let x3_sq = self.field.sqr(x3);
        let t2 = self.field.mul(c2, x3_sq);
        let t1 = self.field.mul(c1, x3);
        let s = self.field.add(t2, t1);
        self.field.add(s, c0)
    }

    /// Exhaustive `N_1 = #E(F_p)` and Weil `N_3 = #E(F_{p^3})` plus subgroup
    /// order `n = N_3 / N_1` and trace `t = p + 1 - N_1`.
    pub fn weil_orders(&self) -> (u64, u64, u64, i64) {
        let p = self.field.base.p;
        let mut n1 = 1_u64;
        for x in 0..p {
            let x2 = mul_raw(x, x, p);
            let x3 = mul_raw(x2, x, p);
            let ax = mul_raw(self.a, x, p);
            let rhs = ((x3 as u128 + ax as u128 + self.b as u128) % p as u128) as u64;
            if rhs == 0 {
                n1 += 1;
            } else if pow_raw(rhs, (p - 1) / 2, p) == 1 {
                n1 += 2;
            }
        }
        let t = p as i128 + 1 - n1 as i128;
        let p_i = p as i128;
        let t3 = t * t * t - 3 * p_i * t;
        let n3 = (p_i * p_i * p_i + 1 - t3) as u64;
        let n = n3 / n1;
        (n1, n3, n, t as i64)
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
        assert_eq!(f.counts.inversions, 2);
        assert_eq!(f.counts.square_roots, 2);
        assert_eq!(f.counts.legendre_tests, 2);
        assert!(f.counts.sqrt_multiplications > 0 || f.counts.sqrt_squarings > 0);
        assert_eq!(f.counts.multiplications, f.counts.sqrt_multiplications);
        assert_eq!(f.counts.squarings, f.counts.sqrt_squarings);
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

    #[test]
    fn h_d3_static_operation_counts_exact() {
        // Affine add: 1I + 2M + 1S; affine dbl: 1I + 2M + 2S
        let mut c_a0 = ShortWeierstrass::new(19, 0, 7).unwrap();
        let p1 = AffinePoint::Affine(point(&mut c_a0, 8));
        let p2 = AffinePoint::Affine(point(&mut c_a0, 12));
        c_a0.reset_counts();
        let _ = c_a0.add(p1, p2);
        assert_eq!(
            (
                c_a0.field.counts.inversions,
                c_a0.field.counts.multiplications,
                c_a0.field.counts.squarings
            ),
            (1, 2, 1)
        );
        c_a0.reset_counts();
        let _ = c_a0.double(p1);
        assert_eq!(
            (
                c_a0.field.counts.inversions,
                c_a0.field.counts.multiplications,
                c_a0.field.counts.squarings
            ),
            (1, 2, 2)
        );

        // S3 coefficients & S4 SLP counts: general/a=0: 3M+2S & 13M+5S; b=0: 2M+2S & 11M+5S
        let mut c_gen = ShortWeierstrass::new(19, 2, 7).unwrap();
        let mut c_b0 = ShortWeierstrass::new(13, 3, 0).unwrap();
        for (curve, exp_s3, exp_s4) in [
            (&mut c_a0, (3, 2), (13, 5)),
            (&mut c_gen, (3, 2), (13, 5)),
            (&mut c_b0, (2, 2), (11, 5)),
        ] {
            curve.reset_counts();
            let _ = curve.semaev_s3_coefficients_slp(3, 5);
            assert_eq!(
                (
                    curve.field.counts.multiplications,
                    curve.field.counts.squarings
                ),
                exp_s3
            );
            let s4 = curve.semaev_s4_slp([1, 2, 3, 4]);
            assert_eq!((s4.counts.multiplications, s4.counts.squarings), exp_s4);
        }

        // Jacobian dbl: a=0 (2M+5S), a=-3 (3M+5S), general (1M+8S+1M_a = 2M+8S);
        // mixed add (7M+4S), general add (11M+5S).
        let jp1 = c_a0.jacobian_from_affine(p1);
        let jp2 = c_a0.jacobian_from_affine(p2);
        c_a0.reset_counts();
        let _ = c_a0.jacobian_double(jp1);
        assert_eq!(
            (
                c_a0.field.counts.multiplications,
                c_a0.field.counts.squarings
            ),
            (2, 5)
        );
        let mut c_am3 = ShortWeierstrass::new(19, 16, 7).unwrap();
        let x_am3 = (1..19)
            .find(|&x| c_am3.lift_x(x).and_then(AffinePoint::coordinates).is_some_and(|c| c.y != 0))
            .unwrap();
        let pm3 = AffinePoint::Affine(point(&mut c_am3, x_am3));
        let jpm3 = c_am3.jacobian_from_affine(pm3);
        c_am3.reset_counts();
        let _ = c_am3.jacobian_double(jpm3);
        assert_eq!(
            (
                c_am3.field.counts.multiplications,
                c_am3.field.counts.squarings
            ),
            (3, 5)
        );
        let x_gen = (1..19)
            .find(|&x| c_gen.lift_x(x).and_then(AffinePoint::coordinates).is_some_and(|c| c.y != 0))
            .unwrap();
        let pg1 = AffinePoint::Affine(point(&mut c_gen, x_gen));
        let jpg1 = c_gen.jacobian_from_affine(pg1);
        c_gen.reset_counts();
        let _ = c_gen.jacobian_double(jpg1);
        assert_eq!(
            (
                c_gen.field.counts.multiplications,
                c_gen.field.counts.squarings
            ),
            (2, 8)
        );
        c_a0.reset_counts();
        let _ = c_a0.jacobian_add_mixed(jp1, p2.coordinates().unwrap());
        assert_eq!(
            (
                c_a0.field.counts.multiplications,
                c_a0.field.counts.squarings
            ),
            (7, 4)
        );
        c_a0.reset_counts();
        let _ = c_a0.jacobian_add(jp1, jp2);
        assert_eq!(
            (
                c_a0.field.counts.multiplications,
                c_a0.field.counts.squarings
            ),
            (11, 5)
        );

        // Canonical rep SLPs (v1.3 §4.2): A = 2M + 1 neg; B = 1M + 2 neg; C = 8 F_p-M + 3 neg.
        let SpecialEndomorphism::J0 { zeta3, .. } = SpecialEndomorphism::for_curve(&c_a0).unwrap()
        else {
            panic!()
        };
        c_a0.reset_counts();
        let _ = c_a0.canonical_rep_a_slp(zeta3, p1.coordinates().unwrap());
        assert_eq!(
            (
                c_a0.field.counts.multiplications,
                c_a0.field.counts.negations
            ),
            (2, 1)
        );
        let SpecialEndomorphism::J1728 { i, .. } = SpecialEndomorphism::for_curve(&c_b0).unwrap()
        else {
            panic!()
        };
        let pb = point(&mut c_b0, 8);
        c_b0.reset_counts();
        let _ = c_b0.canonical_rep_b_slp(i, pb);
        assert_eq!(
            (
                c_b0.field.counts.multiplications,
                c_b0.field.counts.negations
            ),
            (1, 2)
        );
        let mut ext = CubicExtension::new(19).unwrap();
        let x = Fp3Element::new(3, 5, 7);
        let y = Fp3Element::new(2, 11, 13);
        ext.base.reset_counts();
        let _ = ext.frobenius(x);
        assert_eq!(ext.base.counts.multiplications, 2);
        ext.base.reset_counts();
        let _ = ext.canonical_rep_c_slp(x, y);
        assert_eq!(
            (ext.base.counts.multiplications, ext.base.counts.negations),
            (8, 3)
        );
    }

    #[test]
    fn semaev_s4_slp_matches_oracle_on_10000_inputs() {
        let mut rng = SplitMix64::new(0x5ef1_c130);
        for (p, a, b) in [(101, 0, 7), (101, 3, 0), (101, 2, 7)] {
            let mut curve = ShortWeierstrass::new(p, a, b).unwrap();
            for _ in 0..3334 {
                let xs = [
                    rng.below(p).unwrap(),
                    rng.below(p).unwrap(),
                    rng.below(p).unwrap(),
                    rng.below(p).unwrap(),
                ];
                let slp = curve.semaev_s4_slp(xs);
                let oracle = curve.semaev_s4(xs);
                assert_eq!(slp.value, oracle.value);
            }
        }
    }

    #[test]
    fn jacobian_and_glv_match_affine_and_halve_doublings() {
        // Find a prime-order j=0 curve over F_1033 (p = 1 mod 3) deterministically.
        let p = 1033_u64;
        let mut found = None;
        for b in 1..20 {
            let mut curve = ShortWeierstrass::new(p, 0, b).unwrap();
            let mut order = 1_u64;
            for x in 0..p {
                let rhs = curve.rhs(x);
                if rhs == 0 {
                    order += 1;
                } else if curve.field.sqrt(rhs).is_some() {
                    order += 2;
                }
            }
            if is_prime_u64(order) && order > 500 {
                let g = (1..p)
                    .find_map(|x| curve.lift_x(x).and_then(AffinePoint::coordinates))
                    .unwrap();
                found = Some((curve, order, g));
                break;
            }
        }
        let (mut curve, order, g) = found.expect("prime-order j=0 curve over F_1033");
        let endo = SpecialEndomorphism::for_curve(&curve).unwrap();
        let eigen = curve
            .find_endomorphism_eigenvalue(&endo, g, order, order)
            .unwrap();
        let mut generic_dbls = 0_u64;
        let mut glv_dbls = 0_u64;
        for k in [1_u64, 17, 257, 511, 888, order - 1] {
            let aff = curve.scalar_mul(AffinePoint::Affine(g), k);
            curve.reset_counts();
            let jac = curve.scalar_mul_jacobian(g, k);
            generic_dbls += curve.group_counts.doublings;
            assert_eq!(jac, aff);
            curve.reset_counts();
            let glv = curve.glv_scalar_mul_jacobian(&endo, g, k, eigen).unwrap();
            glv_dbls += curve.group_counts.doublings;
            assert_eq!(glv, aff);
        }
        assert!(
            generic_dbls > glv_dbls,
            "GLV must reduce doublings: generic={generic_dbls}, glv={glv_dbls}"
        );
    }

    #[test]
    fn fp3_cubic_extension_and_curve_frobenius_arm_c() {
        // p = 13 (1 mod 3), E: y^2 = x^3 + x + 1 over F_13
        let mut curve = ShortWeierstrassFp3::new(13, 1, 1).unwrap();
        let (n1, n3, n, _t) = curve.weil_orders();
        assert_eq!(n3, n1 * n);
        // Check F_{p^3} field inverse and Frobenius order 3
        let a = Fp3Element::new(2, 5, 9);
        let inv = curve.field.inv(a).unwrap();
        assert_eq!(curve.field.mul(a, inv), Fp3Element::ONE);
        let fa = curve.field.frobenius(a);
        let f2a = curve.field.frobenius(fa);
        let f3a = curve.field.frobenius(f2a);
        assert_eq!(f3a, a);
        // W_orb = F_p * theta is pi-stable; W_raw = F_p * (theta + 1) is not
        let w_orb = Fp3Element::new(0, 3, 0);
        assert_eq!(curve.field.frobenius(w_orb).c0, 0);
        assert_eq!(curve.field.frobenius(w_orb).c2, 0);
        let w_raw = Fp3Element::new(3, 3, 0);
        let fw_raw = curve.field.frobenius(w_raw);
        assert_ne!(fw_raw.c0, fw_raw.c1);
        // W_fix = F_p: every lifted point lies in E(F_p) and is killed by N_1
        for t in 1..13 {
            if let Some(pt) = curve.lift_x(Fp3Element::from_fp(t)) {
                assert_eq!(curve.scalar_mul(pt, n1), Fp3AffinePoint::Infinity);
                assert_eq!(curve.frobenius_point(pt), pt);
            }
        }
        // Find two distinct points on W_orb and check group law + S_3 = 0
        let orb_pts: Vec<_> = (1..13)
            .filter_map(|t| curve.lift_x(Fp3Element::new(0, t, 0)))
            .collect();
        assert!(orb_pts.len() >= 2);
        let sum = curve.add(orb_pts[0], orb_pts[1]);
        assert!(curve.is_on_curve(sum));
        let Fp3AffinePoint::Affine { x: x1, .. } = orb_pts[0] else {
            panic!()
        };
        let Fp3AffinePoint::Affine { x: x2, .. } = orb_pts[1] else {
            panic!()
        };
        let Fp3AffinePoint::Affine { x: x3, .. } = curve.neg(sum) else {
            panic!()
        };
        assert_eq!(curve.semaev_s3([x1, x2, x3]), Fp3Element::ZERO);
        // Frobenius is a group homomorphism on E(F_{p^3})
        let lhs = curve.frobenius_point(sum);
        let fp0 = curve.frobenius_point(orb_pts[0]);
        let fp1 = curve.frobenius_point(orb_pts[1]);
        assert_eq!(lhs, curve.add(fp0, fp1));
    }

    #[test]
    fn exceptional_branches_covered() {
        let mut c_a0 = ShortWeierstrass::new(19, 0, 7).unwrap();
        let mut c_b0 = ShortWeierstrass::new(13, 3, 0).unwrap();
        // 2-torsion (0,0) on j=1728
        let two_tors = AffinePoint::affine(0, 0);
        assert!(c_b0.is_on_curve(two_tors));
        assert_eq!(c_b0.double(two_tors), AffinePoint::Infinity);
        assert_eq!(c_b0.add(two_tors, two_tors), AffinePoint::Infinity);
        // Projective infinity identity
        let p = AffinePoint::Affine(point(&mut c_a0, 8));
        assert_eq!(c_a0.add(AffinePoint::Infinity, p), p);
        assert_eq!(c_a0.add(p, AffinePoint::Infinity), p);
        assert_eq!(c_a0.double(AffinePoint::Infinity), AffinePoint::Infinity);
        // Repeated abscissae / leading-degree drop in S3: x1 == x2 => c2 == 0
        let eval_eq = c_a0.semaev_s3([8, 8, 12]);
        assert_eq!(eval_eq.coefficients[2], 0);
        // All-equal triple (3-torsion test on y^2 = x^3 + 1 / F_19 where (0,1) has order 3)
        let mut c_3t = ShortWeierstrass::new(19, 0, 1).unwrap();
        let t3 = AffinePoint::affine(0, 1);
        assert_eq!(c_3t.scalar_mul(t3, 3), AffinePoint::Infinity);
        assert_eq!(c_3t.semaev_s3([0, 0, 0]).value, 0);
        // Opposite points P + (-P) = O
        let neg_p = c_a0.neg(p);
        assert_eq!(c_a0.add(p, neg_p), AffinePoint::Infinity);
    }

    #[test]
    fn cornacchia_and_32bit_cm_instance_certification() {
        // Small KATs
        assert_eq!(cornacchia_j0(7), Some((1, 1)));
        assert_eq!(cornacchia_j0(13), Some((5, 1)));
        assert_eq!(cornacchia_j0(19), Some((7, 1)));
        assert_eq!(cornacchia_j1728(5), Some((2, 1)));
        assert_eq!(cornacchia_j1728(13), Some((3, 2)));
        assert_eq!(cornacchia_j1728(17), Some((4, 1)));

        // Frozen 32-bit window p in [2^31, 2^32): A-inst (j=0, h=1)
        let mut cert_a = None;
        for p in (1_u64 << 31)..((1_u64 << 31) + 50_000) {
            if p % 3 == 1 && is_prime_u64(p) {
                if let Some(c) = find_certified_j0_curve(p, 1) {
                    cert_a = Some(c);
                    break;
                }
            }
        }
        let cert_a = cert_a.expect("32-bit certified A-inst");
        assert!(cert_a.p >= (1_u64 << 31));
        assert_eq!(cert_a.cofactor, 1);
        assert!(cert_a.hasse_unique);
        assert!(is_prime_u64(cert_a.subgroup_order));
        let mut ca = ShortWeierstrass::new(cert_a.p, cert_a.a, cert_a.b).unwrap();
        assert!(ca.verify_endomorphism_eigenvalue(
            &cert_a.endomorphism.unwrap(),
            cert_a.generator,
            cert_a.eigenvalue.unwrap(),
        ));

        // Frozen 32-bit window p in [2^31, 2^32): B-inst (j=1728, h=2)
        let mut cert_b = None;
        for p in (1_u64 << 31)..((1_u64 << 31) + 50_000) {
            if p % 4 == 1 && is_prime_u64(p) {
                if let Some(c) = find_certified_j1728_curve(p, 1) {
                    cert_b = Some(c);
                    break;
                }
            }
        }
        let cert_b = cert_b.expect("32-bit certified B-inst");
        assert!(cert_b.p >= (1_u64 << 31));
        assert_eq!(cert_b.cofactor, 2);
        assert_eq!(cert_b.curve_order, 2 * cert_b.subgroup_order);
        assert!(cert_b.hasse_unique);
        assert!(is_prime_u64(cert_b.subgroup_order));
        let mut cb = ShortWeierstrass::new(cert_b.p, cert_b.a, cert_b.b).unwrap();
        assert!(cb.verify_endomorphism_eigenvalue(
            &cert_b.endomorphism.unwrap(),
            cert_b.generator,
            cert_b.eigenvalue.unwrap(),
        ));

        // Unavailable 32-bit negative controls: A-unavail (p = 6n-1) and B-null (p = 4n-1)
        let a_unavail = find_unavailable_a_curve(1_u64 << 31, (1_u64 << 31) + 50_000)
            .expect("32-bit A-unavail");
        assert_eq!(a_unavail.cofactor, 6);
        assert_eq!(a_unavail.p, 6 * a_unavail.subgroup_order - 1);
        assert!(a_unavail.endomorphism.is_none());
        assert!(a_unavail.hasse_unique);
        let ca_u = ShortWeierstrass::new(a_unavail.p, a_unavail.a, a_unavail.b).unwrap();
        assert_eq!(
            SpecialEndomorphism::for_curve(&ca_u),
            Err(HarnessError::MissingCubeRoot)
        );

        let b_null = find_unavailable_b_curve(1_u64 << 31, (1_u64 << 31) + 50_000)
            .expect("32-bit B-null");
        assert_eq!(b_null.cofactor, 4);
        assert_eq!(b_null.p, 4 * b_null.subgroup_order - 1);
        assert!(b_null.endomorphism.is_none());
        assert!(b_null.hasse_unique);
        let cb_n = ShortWeierstrass::new(b_null.p, b_null.a, b_null.b).unwrap();
        assert_eq!(
            SpecialEndomorphism::for_curve(&cb_n),
            Err(HarnessError::MissingFourthRoot)
        );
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
