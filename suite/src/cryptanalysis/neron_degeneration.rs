//! Exact auxiliary-prime degeneration certificates on the frozen order-five model.
//!
//! The map is induced by global rational torsion, good reduction at the source
//! prime, and split multiplicative reduction at a distinct auxiliary prime.
//! Destination finite-field DLP and the section-table scan are charged; this
//! module is a correctness instrument, not a sub-rho attack.

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{ToPrimitive, Zero};
use serde::Serialize;
use std::fmt;

#[derive(Clone, Debug, Default, Eq, PartialEq, Serialize)]
pub struct StageCost {
    pub rational_group_operations: u64,
    pub finite_group_operations: u64,
    pub field_multiplications: u64,
    pub field_inversions: u64,
    pub torus_multiplications: u64,
    pub equality_checks: u64,
    pub certificate_checks: u64,
}

impl StageCost {
    fn add_assign(&mut self, other: &Self) {
        self.rational_group_operations += other.rational_group_operations;
        self.finite_group_operations += other.finite_group_operations;
        self.field_multiplications += other.field_multiplications;
        self.field_inversions += other.field_inversions;
        self.torus_multiplications += other.torus_multiplications;
        self.equality_checks += other.equality_checks;
        self.certificate_checks += other.certificate_checks;
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum GlobalPoint {
    Infinity,
    Affine(BigRational, BigRational),
}

impl GlobalPoint {
    fn integer(x: i64, y: i64) -> Self {
        Self::Affine(
            BigRational::from_integer(BigInt::from(x)),
            BigRational::from_integer(BigInt::from(y)),
        )
    }

    fn reduce(&self, field: &FpField, work: &mut StageCost) -> Result<FpPoint, String> {
        match self {
            Self::Infinity => Ok(FpPoint::Infinity),
            Self::Affine(x, y) => Ok(FpPoint::Affine {
                x: field.reduce_rational(x, work)?,
                y: field.reduce_rational(y, work)?,
            }),
        }
    }
}

#[derive(Clone, Debug)]
struct GlobalCurve {
    a1: BigInt,
    a2: BigInt,
    a3: BigInt,
    a4: BigInt,
    a6: BigInt,
}

impl GlobalCurve {
    fn new(a1: i64, a2: i64, a3: i64, a4: i64, a6: i64) -> Self {
        Self {
            a1: BigInt::from(a1),
            a2: BigInt::from(a2),
            a3: BigInt::from(a3),
            a4: BigInt::from(a4),
            a6: BigInt::from(a6),
        }
    }

    fn rational(&self, value: &BigInt) -> BigRational {
        BigRational::from_integer(value.clone())
    }

    fn on_curve(&self, point: &GlobalPoint) -> bool {
        match point {
            GlobalPoint::Infinity => true,
            GlobalPoint::Affine(x, y) => {
                y * y + self.rational(&self.a1) * x * y + self.rational(&self.a3) * y
                    == x * x * x
                        + self.rational(&self.a2) * x * x
                        + self.rational(&self.a4) * x
                        + self.rational(&self.a6)
            }
        }
    }

    fn neg(&self, point: &GlobalPoint, work: &mut StageCost) -> GlobalPoint {
        work.rational_group_operations += 1;
        match point {
            GlobalPoint::Infinity => GlobalPoint::Infinity,
            GlobalPoint::Affine(x, y) => GlobalPoint::Affine(
                x.clone(),
                -y - self.rational(&self.a1) * x - self.rational(&self.a3),
            ),
        }
    }

    fn add(
        &self,
        left: &GlobalPoint,
        right: &GlobalPoint,
        work: &mut StageCost,
    ) -> Result<GlobalPoint, String> {
        work.rational_group_operations += 1;
        if !self.on_curve(left) || !self.on_curve(right) {
            return Err("global group input is off the curve".into());
        }
        match (left, right) {
            (GlobalPoint::Infinity, other) | (other, GlobalPoint::Infinity) => Ok(other.clone()),
            (GlobalPoint::Affine(x1, y1), GlobalPoint::Affine(x2, y2)) => {
                let a1 = self.rational(&self.a1);
                let a2 = self.rational(&self.a2);
                let a3 = self.rational(&self.a3);
                let a4 = self.rational(&self.a4);
                if x1 == x2 && (y1 + y2 + &a1 * x1 + &a3).is_zero() {
                    return Ok(GlobalPoint::Infinity);
                }
                let lambda = if left == right {
                    let denominator =
                        BigRational::from_integer(BigInt::from(2)) * y1 + &a1 * x1 + &a3;
                    if denominator.is_zero() {
                        return Ok(GlobalPoint::Infinity);
                    }
                    (BigRational::from_integer(BigInt::from(3)) * x1 * x1
                        + BigRational::from_integer(BigInt::from(2)) * &a2 * x1
                        + &a4
                        - &a1 * y1)
                        / denominator
                } else {
                    if x1 == x2 {
                        return Err("equal-x global points are neither equal nor inverse".into());
                    }
                    (y2 - y1) / (x2 - x1)
                };
                let nu = y1 - &lambda * x1;
                let x3 = &lambda * &lambda + &a1 * &lambda - a2 - x1 - x2;
                let y3 = -(&lambda + &a1) * &x3 - nu - a3;
                let result = GlobalPoint::Affine(x3, y3);
                if !self.on_curve(&result) {
                    return Err("global group formula produced an off-curve point".into());
                }
                Ok(result)
            }
        }
    }

    fn scalar_mul(
        &self,
        mut scalar: u64,
        point: &GlobalPoint,
        work: &mut StageCost,
    ) -> Result<GlobalPoint, String> {
        let mut result = GlobalPoint::Infinity;
        let mut addend = point.clone();
        while scalar != 0 {
            if scalar & 1 == 1 {
                result = self.add(&result, &addend, work)?;
            }
            scalar >>= 1;
            if scalar != 0 {
                addend = self.add(&addend, &addend, work)?;
            }
        }
        Ok(result)
    }

    fn invariants(&self) -> (BigInt, BigInt) {
        let four = BigInt::from(4);
        let eight = BigInt::from(8);
        let nine = BigInt::from(9);
        let twenty_four = BigInt::from(24);
        let twenty_seven = BigInt::from(27);
        let b2 = &self.a1 * &self.a1 + &four * &self.a2;
        let b4 = BigInt::from(2) * &self.a4 + &self.a1 * &self.a3;
        let b6 = &self.a3 * &self.a3 + &four * &self.a6;
        let b8 = &self.a1 * &self.a1 * &self.a6 + &four * &self.a2 * &self.a6
            - &self.a1 * &self.a3 * &self.a4
            + &self.a2 * &self.a3 * &self.a3
            - &self.a4 * &self.a4;
        let c4 = &b2 * &b2 - &twenty_four * &b4;
        let discriminant = -&b2 * &b2 * &b8 - &eight * &b4 * &b4 * &b4 - &twenty_seven * &b6 * &b6
            + &nine * &b2 * &b4 * &b6;
        (discriminant, c4)
    }

    fn reduce(&self, field: &FpField) -> FpCurve {
        FpCurve {
            field: field.clone(),
            a1: field.reduce_integer(&self.a1),
            a2: field.reduce_integer(&self.a2),
            a3: field.reduce_integer(&self.a3),
            a4: field.reduce_integer(&self.a4),
            a6: field.reduce_integer(&self.a6),
        }
    }
}

#[derive(Clone, Debug)]
struct FpField {
    p: u64,
}

impl FpField {
    fn new(p: u64) -> Result<Self, String> {
        if p < 3 {
            return Err("the frozen odd-prime fields require p >= 3".into());
        }
        Ok(Self { p })
    }

    fn reduce_integer(&self, value: &BigInt) -> u64 {
        value
            .mod_floor(&BigInt::from(self.p))
            .to_u64()
            .expect("reduction is bounded by the u64 modulus")
    }

    fn reduce_rational(&self, value: &BigRational, work: &mut StageCost) -> Result<u64, String> {
        let numerator = self.reduce_integer(value.numer());
        let denominator = self.reduce_integer(value.denom());
        Ok(self.mul(numerator, self.inv(denominator, work)?, work))
    }

    fn add(&self, left: u64, right: u64) -> u64 {
        ((left as u128 + right as u128) % self.p as u128) as u64
    }

    fn neg(&self, value: u64) -> u64 {
        if value == 0 {
            0
        } else {
            self.p - value
        }
    }

    fn sub(&self, left: u64, right: u64) -> u64 {
        self.add(left, self.neg(right))
    }

    fn mul(&self, left: u64, right: u64, work: &mut StageCost) -> u64 {
        work.field_multiplications += 1;
        ((left as u128 * right as u128) % self.p as u128) as u64
    }

    fn inv(&self, value: u64, work: &mut StageCost) -> Result<u64, String> {
        work.field_inversions += 1;
        if value == 0 {
            return Err("zero has no field inverse".into());
        }
        let mut old_r = self.p as i128;
        let mut r = value as i128;
        let mut old_t = 0i128;
        let mut t = 1i128;
        while r != 0 {
            let quotient = old_r / r;
            (old_r, r) = (r, old_r - quotient * r);
            (old_t, t) = (t, old_t - quotient * t);
        }
        if old_r != 1 {
            return Err("field inverse does not exist".into());
        }
        Ok(old_t.rem_euclid(self.p as i128) as u64)
    }

    fn pow(&self, mut base: u64, mut exponent: u64, work: &mut StageCost) -> u64 {
        let mut result = 1;
        while exponent != 0 {
            if exponent & 1 == 1 {
                result = self.mul(result, base, work);
            }
            exponent >>= 1;
            if exponent != 0 {
                base = self.mul(base, base, work);
            }
        }
        result
    }
}

fn counted_mul(field: &FpField, left: u64, right: u64, work: &mut StageCost) -> u64 {
    field.mul(left, right, work)
}

fn counted_inv(field: &FpField, value: u64, work: &mut StageCost) -> Result<u64, String> {
    field.inv(value, work)
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum FpPoint {
    Infinity,
    Affine { x: u64, y: u64 },
}

impl fmt::Display for FpPoint {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Infinity => write!(formatter, "O"),
            Self::Affine { x, y } => write!(formatter, "({x},{y})"),
        }
    }
}

#[derive(Clone, Debug)]
struct FpCurve {
    field: FpField,
    a1: u64,
    a2: u64,
    a3: u64,
    a4: u64,
    a6: u64,
}

impl FpCurve {
    fn on_curve(&self, point: &FpPoint, work: &mut StageCost) -> bool {
        match *point {
            FpPoint::Infinity => true,
            FpPoint::Affine { x, y } => {
                let f = &self.field;
                f.add(
                    f.mul(y, y, work),
                    f.add(
                        f.mul(f.mul(self.a1, x, work), y, work),
                        f.mul(self.a3, y, work),
                    ),
                ) == f.add(
                    f.mul(f.mul(x, x, work), x, work),
                    f.add(
                        f.mul(f.mul(self.a2, x, work), x, work),
                        f.add(f.mul(self.a4, x, work), self.a6),
                    ),
                )
            }
        }
    }

    fn neg(&self, point: &FpPoint, work: &mut StageCost) -> FpPoint {
        work.finite_group_operations += 1;
        match *point {
            FpPoint::Infinity => FpPoint::Infinity,
            FpPoint::Affine { x, y } => FpPoint::Affine {
                x,
                y: self.field.neg(
                    self.field
                        .add(y, self.field.add(self.field.mul(self.a1, x, work), self.a3)),
                ),
            },
        }
    }

    fn add(
        &self,
        left: &FpPoint,
        right: &FpPoint,
        work: &mut StageCost,
    ) -> Result<FpPoint, String> {
        work.finite_group_operations += 1;
        if !self.on_curve(left, work) || !self.on_curve(right, work) {
            return Err("finite group input is off the curve".into());
        }
        match (*left, *right) {
            (FpPoint::Infinity, other) | (other, FpPoint::Infinity) => Ok(other),
            (FpPoint::Affine { x: x1, y: y1 }, FpPoint::Affine { x: x2, y: y2 }) => {
                let f = &self.field;
                if x1 == x2
                    && f.add(
                        f.add(y1, y2),
                        f.add(counted_mul(f, self.a1, x1, work), self.a3),
                    ) == 0
                {
                    return Ok(FpPoint::Infinity);
                }
                let lambda = if left == right {
                    let denominator = f.add(
                        f.add(
                            counted_mul(f, 2, y1, work),
                            counted_mul(f, self.a1, x1, work),
                        ),
                        self.a3,
                    );
                    if denominator == 0 {
                        return Ok(FpPoint::Infinity);
                    }
                    let numerator = f.sub(
                        f.add(
                            f.add(
                                counted_mul(f, 3, counted_mul(f, x1, x1, work), work),
                                counted_mul(f, 2, counted_mul(f, self.a2, x1, work), work),
                            ),
                            self.a4,
                        ),
                        counted_mul(f, self.a1, y1, work),
                    );
                    counted_mul(f, numerator, counted_inv(f, denominator, work)?, work)
                } else {
                    if x1 == x2 {
                        return Err("equal-x finite points are neither equal nor inverse".into());
                    }
                    counted_mul(f, f.sub(y2, y1), counted_inv(f, f.sub(x2, x1), work)?, work)
                };
                let nu = f.sub(y1, counted_mul(f, lambda, x1, work));
                let x3 = f.sub(
                    f.sub(
                        f.add(
                            counted_mul(f, lambda, lambda, work),
                            counted_mul(f, self.a1, lambda, work),
                        ),
                        f.add(x1, x2),
                    ),
                    self.a2,
                );
                let y3 = f.sub(
                    f.sub(f.neg(counted_mul(f, f.add(lambda, self.a1), x3, work)), nu),
                    self.a3,
                );
                let result = FpPoint::Affine { x: x3, y: y3 };
                if !self.on_curve(&result, work) {
                    return Err("finite group formula produced an off-curve point".into());
                }
                Ok(result)
            }
        }
    }

    fn scalar_mul(
        &self,
        mut scalar: u64,
        point: &FpPoint,
        work: &mut StageCost,
    ) -> Result<FpPoint, String> {
        let mut result = FpPoint::Infinity;
        let mut addend = *point;
        while scalar != 0 {
            if scalar & 1 == 1 {
                result = self.add(&result, &addend, work)?;
            }
            scalar >>= 1;
            if scalar != 0 {
                addend = self.add(&addend, &addend, work)?;
            }
        }
        Ok(result)
    }

    fn enumerate_points(&self, work: &mut StageCost) -> Vec<FpPoint> {
        let mut points = vec![FpPoint::Infinity];
        for x in 0..self.field.p {
            for y in 0..self.field.p {
                work.certificate_checks += 1;
                let point = FpPoint::Affine { x, y };
                if self.on_curve(&point, work) {
                    points.push(point);
                }
            }
        }
        points
    }

    fn invariants(&self, work: &mut StageCost) -> (u64, u64) {
        let f = &self.field;
        let b2 = f.add(f.mul(self.a1, self.a1, work), f.mul(4, self.a2, work));
        let b4 = f.add(f.mul(2, self.a4, work), f.mul(self.a1, self.a3, work));
        let b6 = f.add(f.mul(self.a3, self.a3, work), f.mul(4, self.a6, work));
        let b8 = f.add(
            f.sub(
                f.add(
                    f.mul(f.mul(self.a1, self.a1, work), self.a6, work),
                    f.mul(f.mul(4, self.a2, work), self.a6, work),
                ),
                f.mul(f.mul(self.a1, self.a3, work), self.a4, work),
            ),
            f.sub(
                f.mul(self.a2, f.mul(self.a3, self.a3, work), work),
                f.mul(self.a4, self.a4, work),
            ),
        );
        let c4 = f.sub(f.mul(b2, b2, work), f.mul(24, b4, work));
        let discriminant = f.add(
            f.sub(
                f.sub(
                    f.neg(f.mul(f.mul(b2, b2, work), b8, work)),
                    f.mul(8, f.mul(f.mul(b4, b4, work), b4, work), work),
                ),
                f.mul(27, f.mul(b6, b6, work), work),
            ),
            f.mul(f.mul(9, b2, work), f.mul(b4, b6, work), work),
        );
        (discriminant, c4)
    }
}

#[derive(Clone, Debug)]
struct NodalModel {
    curve: FpCurve,
    node: FpPoint,
    tangent_slopes: (u64, u64),
}

impl NodalModel {
    fn new(curve: FpCurve, work: &mut StageCost) -> Result<Self, String> {
        let (discriminant, c4) = curve.invariants(work);
        work.certificate_checks += 2;
        if discriminant != 0 || c4 == 0 {
            return Err("special fibre is not multiplicative".into());
        }
        let f = &curve.field;
        let mut nodes = Vec::new();
        for x in 0..f.p {
            for y in 0..f.p {
                work.certificate_checks += 1;
                let point = FpPoint::Affine { x, y };
                let fx = f.sub(
                    f.mul(curve.a1, y, work),
                    f.add(
                        f.add(
                            f.mul(3, f.mul(x, x, work), work),
                            f.mul(f.mul(2, curve.a2, work), x, work),
                        ),
                        curve.a4,
                    ),
                );
                let fy = f.add(f.add(f.mul(2, y, work), f.mul(curve.a1, x, work)), curve.a3);
                if curve.on_curve(&point, work) && fx == 0 && fy == 0 {
                    nodes.push(point);
                }
            }
        }
        let [node @ FpPoint::Affine { .. }] = nodes.as_slice() else {
            return Err(format!("expected exactly one node, found {}", nodes.len()));
        };
        let node = *node;
        let FpPoint::Affine { x: h, .. } = node else {
            unreachable!()
        };
        let quadratic_x2 = f.sub(f.neg(f.mul(3, h, work)), curve.a2);
        let mut slopes = Vec::new();
        for t in 0..f.p {
            work.certificate_checks += 1;
            let tangent = f.add(
                f.add(quadratic_x2, f.mul(curve.a1, t, work)),
                f.mul(t, t, work),
            );
            if tangent == 0 {
                slopes.push(t);
            }
        }
        let [s1, s2] = slopes.as_slice() else {
            return Err("split nodal model requires two rational tangent slopes".into());
        };
        if s1 == s2 {
            return Err("repeated tangent slope is cuspidal".into());
        }
        Ok(Self {
            curve,
            node,
            tangent_slopes: (*s1, *s2),
        })
    }

    fn require_smooth(&self, point: &FpPoint, work: &mut StageCost) -> Result<(), String> {
        if !self.curve.on_curve(point, work) {
            return Err("point is not on the nodal cubic".into());
        }
        if point == &self.node {
            return Err("node is excluded from the smooth-locus group".into());
        }
        Ok(())
    }

    fn add_smooth(
        &self,
        left: &FpPoint,
        right: &FpPoint,
        work: &mut StageCost,
    ) -> Result<FpPoint, String> {
        self.require_smooth(left, work)?;
        self.require_smooth(right, work)?;
        let result = self.curve.add(left, right, work)?;
        self.require_smooth(&result, work)?;
        Ok(result)
    }

    fn torus_forward(&self, point: &FpPoint, work: &mut StageCost) -> Result<u64, String> {
        self.require_smooth(point, work)?;
        work.certificate_checks += 1;
        if point == &FpPoint::Infinity {
            return Ok(1);
        }
        let FpPoint::Affine { x, y } = *point else {
            unreachable!()
        };
        let FpPoint::Affine { x: h, y: k } = self.node else {
            unreachable!()
        };
        let f = &self.curve.field;
        let translated_x = f.sub(x, h);
        if translated_x == 0 {
            return Err("smooth affine point lies on the nodal vertical support".into());
        }
        let t = counted_mul(f, f.sub(y, k), counted_inv(f, translated_x, work)?, work);
        let (s1, s2) = self.tangent_slopes;
        let numerator = f.sub(t, s1);
        let denominator = f.sub(t, s2);
        if numerator == 0 || denominator == 0 {
            return Err("smooth point maps to a nodal tangent branch".into());
        }
        Ok(counted_mul(
            f,
            numerator,
            counted_inv(f, denominator, work)?,
            work,
        ))
    }

    fn torus_inverse(&self, value: u64, work: &mut StageCost) -> Result<FpPoint, String> {
        if value == 0 {
            return Err("zero is outside the multiplicative torus".into());
        }
        if value == 1 {
            return Ok(FpPoint::Infinity);
        }
        let f = &self.curve.field;
        let (s1, s2) = self.tangent_slopes;
        let t = counted_mul(
            f,
            f.sub(s1, counted_mul(f, value, s2, work)),
            counted_inv(f, f.sub(1, value), work)?,
            work,
        );
        let FpPoint::Affine { x: h, .. } = self.node else {
            unreachable!()
        };
        let quadratic_x2 = f.sub(f.neg(counted_mul(f, 3, h, work)), self.curve.a2);
        let quadratic = f.add(
            quadratic_x2,
            f.add(
                counted_mul(f, self.curve.a1, t, work),
                counted_mul(f, t, t, work),
            ),
        );
        let cubic = f.neg(1);
        let x_local = counted_mul(f, f.neg(quadratic), counted_inv(f, cubic, work)?, work);
        let y_local = counted_mul(f, t, x_local, work);
        let FpPoint::Affine { x: h, y: k } = self.node else {
            unreachable!()
        };
        let point = FpPoint::Affine {
            x: f.add(x_local, h),
            y: f.add(y_local, k),
        };
        self.require_smooth(&point, work)?;
        work.equality_checks += 1;
        if self.torus_forward(&point, work)? != value {
            return Err("torus inverse does not round trip".into());
        }
        Ok(point)
    }
}

#[derive(Clone, Debug)]
struct Section {
    global: GlobalPoint,
    source: FpPoint,
    special: FpPoint,
    torus: u64,
}

#[derive(Clone, Debug, Serialize)]
pub struct TargetCertificate {
    target: String,
    torus_target: u64,
    recovered_scalar: u64,
    source_replay: bool,
    transport: StageCost,
    destination: StageCost,
    return_map: StageCost,
}

#[derive(Clone, Debug, Serialize)]
pub struct ObstructionCertificate {
    curve: String,
    subgroup_order: u64,
    generator: String,
    rational_global_section_exists: bool,
    reason: String,
}

#[derive(Clone, Debug, Serialize)]
pub struct FrozenCertificate {
    pub schema: String,
    pub global_curve: String,
    pub global_discriminant: String,
    pub global_c4: String,
    pub source_prime: u64,
    pub auxiliary_prime: u64,
    pub source_group_order: usize,
    pub global_generator_order: u64,
    pub special_node: String,
    pub tangent_slopes: [u64; 2],
    pub torus_generator: u64,
    pub torus_generator_order: u64,
    pub homomorphism_pairs: usize,
    pub inverse_round_trips: usize,
    pub targets: Vec<TargetCertificate>,
    pub obstructions: Vec<ObstructionCertificate>,
    pub model_construction: StageCost,
    pub transport: StageCost,
    pub destination: StageCost,
    pub return_map: StageCost,
    pub cold_total: StageCost,
}

fn torus_mul(field: &FpField, left: u64, right: u64, work: &mut StageCost) -> u64 {
    work.torus_multiplications += 1;
    counted_mul(field, left, right, work)
}

fn bounded_destination_dlog(
    nodal: &NodalModel,
    generator: u64,
    target: u64,
    order: u64,
    work: &mut StageCost,
) -> Result<u64, String> {
    let mut power = 1;
    for scalar in 0..order {
        work.equality_checks += 1;
        if power == target {
            let mut replay = 1;
            for _ in 0..scalar {
                replay = torus_mul(&nodal.curve.field, replay, generator, work);
            }
            work.equality_checks += 1;
            if replay != target {
                return Err("destination power replay failed".into());
            }
            return Ok(scalar);
        }
        power = torus_mul(&nodal.curve.field, power, generator, work);
    }
    Err("target is outside the generated destination subgroup".into())
}

fn coordinate_transport(
    target: &FpPoint,
    sections: &[Section],
    work: &mut StageCost,
) -> Result<u64, String> {
    let mut image = None;
    for section in sections
        .iter()
        .filter(|section| section.source != FpPoint::Infinity)
    {
        work.equality_checks += 1;
        if &section.source == target && image.replace(section.torus).is_some() {
            return Err("source target has multiple global section lifts".into());
        }
    }
    image.ok_or_else(|| "source target has no global torsion section".into())
}

pub fn run_frozen_certificate() -> Result<FrozenCertificate, String> {
    let mut model_construction = StageCost::default();
    let global_curve = GlobalCurve::new(0, -1, -1, 0, 0);
    let global_generator = GlobalPoint::integer(0, 0);
    let (discriminant, c4) = global_curve.invariants();
    model_construction.certificate_checks += 2;
    if discriminant != BigInt::from(-11) || c4 != BigInt::from(16) {
        return Err("frozen global invariants changed".into());
    }
    model_construction.certificate_checks += 1;
    if !global_curve.on_curve(&global_generator) {
        return Err("global generator is off the curve".into());
    }
    for scalar in 1..5 {
        model_construction.equality_checks += 1;
        if global_curve.scalar_mul(scalar, &global_generator, &mut model_construction)?
            == GlobalPoint::Infinity
        {
            return Err("global generator has smaller than frozen order".into());
        }
    }
    model_construction.equality_checks += 1;
    if global_curve.scalar_mul(5, &global_generator, &mut model_construction)?
        != GlobalPoint::Infinity
    {
        return Err("global generator does not have order five".into());
    }

    let source_field = FpField::new(5)?;
    let auxiliary_field = FpField::new(11)?;
    model_construction.certificate_checks += 2;
    if discriminant.mod_floor(&BigInt::from(5)) == BigInt::zero()
        || discriminant.mod_floor(&BigInt::from(11)) != BigInt::zero()
        || c4.mod_floor(&BigInt::from(11)) == BigInt::zero()
    {
        return Err("good-source/multiplicative-auxiliary hypotheses failed".into());
    }
    let source_curve = global_curve.reduce(&source_field);
    let special_curve = global_curve.reduce(&auxiliary_field);
    let source_points = source_curve.enumerate_points(&mut model_construction);
    model_construction.equality_checks += 1;
    if source_points.len() != 5 {
        return Err(format!(
            "source group has order {}, not five",
            source_points.len()
        ));
    }
    let nodal = NodalModel::new(special_curve, &mut model_construction)?;

    let mut sections = vec![Section {
        global: GlobalPoint::Infinity,
        source: FpPoint::Infinity,
        special: FpPoint::Infinity,
        torus: 1,
    }];
    let mut current = GlobalPoint::Infinity;
    for _ in 1..5 {
        current = global_curve.add(&current, &global_generator, &mut model_construction)?;
        let source = current.reduce(&source_field, &mut model_construction)?;
        let special = current.reduce(&auxiliary_field, &mut model_construction)?;
        model_construction.certificate_checks += 2;
        if !source_points.contains(&source) {
            return Err("global section reduction is outside the source group".into());
        }
        let torus = nodal.torus_forward(&special, &mut model_construction)?;
        sections.push(Section {
            global: current.clone(),
            source,
            special,
            torus,
        });
    }
    model_construction.equality_checks += 3;
    if global_curve.neg(&sections[1].global, &mut model_construction) != sections[4].global
        || source_curve.neg(&sections[1].source, &mut model_construction) != sections[4].source
        || nodal
            .curve
            .neg(&sections[1].special, &mut model_construction)
            != sections[4].special
    {
        return Err("global/source/special negation certificate failed".into());
    }
    for left in 0..sections.len() {
        for right in 0..sections.len() {
            let expected = global_curve.add(
                &sections[left].global,
                &sections[right].global,
                &mut model_construction,
            )?;
            let expected_source = expected.reduce(&source_field, &mut model_construction)?;
            let expected_special = expected.reduce(&auxiliary_field, &mut model_construction)?;
            model_construction.equality_checks += 2;
            if expected_source
                != source_curve.add(
                    &sections[left].source,
                    &sections[right].source,
                    &mut model_construction,
                )?
            {
                return Err("global/source reduction is not homomorphic".into());
            }
            if expected_special
                != nodal.curve.add(
                    &sections[left].special,
                    &sections[right].special,
                    &mut model_construction,
                )?
            {
                return Err("global/special reduction is not homomorphic".into());
            }
        }
    }

    let torus_generator = sections[1].torus;
    model_construction.equality_checks += 1;
    if torus_generator == 1 || auxiliary_field.pow(torus_generator, 5, &mut model_construction) != 1
    {
        return Err("destination generator does not have exact order five".into());
    }
    model_construction.equality_checks += 1;
    if (auxiliary_field.p - 1) % 5 != 0 {
        return Err("subgroup order does not divide the split torus order".into());
    }

    let mut transport = StageCost::default();
    let mut homomorphism_pairs = 0;
    for left in &sections {
        for right in &sections {
            let sum = nodal.add_smooth(&left.special, &right.special, &mut transport)?;
            let forward = nodal.torus_forward(&sum, &mut transport)?;
            let product = torus_mul(&auxiliary_field, left.torus, right.torus, &mut transport);
            transport.equality_checks += 1;
            if forward != product {
                return Err("nodal chord/tangent and torus laws disagree".into());
            }
            homomorphism_pairs += 1;
        }
    }
    let mut inverse_round_trips = 0;
    for section in &sections {
        let point = nodal.torus_inverse(section.torus, &mut transport)?;
        transport.equality_checks += 1;
        if point != section.special {
            return Err("inverse torus point differs from the global section reduction".into());
        }
        inverse_round_trips += 1;
    }

    let mut targets = Vec::new();
    let mut destination = StageCost::default();
    let mut return_map = StageCost::default();
    for evaluator_scalar in 1..5u64 {
        let target = sections[evaluator_scalar as usize].source;
        let mut target_transport = StageCost::default();
        let torus_target = coordinate_transport(&target, &sections, &mut target_transport)?;
        let mut target_destination = StageCost::default();
        let recovered_scalar = bounded_destination_dlog(
            &nodal,
            torus_generator,
            torus_target,
            5,
            &mut target_destination,
        )?;
        let mut target_return = StageCost::default();
        let replay =
            source_curve.scalar_mul(recovered_scalar, &sections[1].source, &mut target_return)?;
        target_return.equality_checks += 1;
        if replay != target || recovered_scalar != evaluator_scalar {
            return Err("coordinate-only source recovery replay failed".into());
        }
        transport.add_assign(&target_transport);
        destination.add_assign(&target_destination);
        return_map.add_assign(&target_return);
        targets.push(TargetCertificate {
            target: target.to_string(),
            torus_target,
            recovered_scalar,
            source_replay: true,
            transport: target_transport,
            destination: target_destination,
            return_map: target_return,
        });
    }

    let mut obstructions = Vec::new();
    for (prime, a4, a6, x, y, order) in [(7, 0, 3, 1, 2, 13), (67, 3, 5, 1, 3, 53)] {
        let field = FpField::new(prime)?;
        let curve = GlobalCurve::new(0, 0, 0, a4, a6).reduce(&field);
        let generator = GlobalPoint::integer(x, y).reduce(&field, &mut model_construction)?;
        let points = curve.enumerate_points(&mut model_construction);
        let multiple = curve.scalar_mul(order, &generator, &mut model_construction)?;
        model_construction.equality_checks += 4;
        if !curve.on_curve(&generator, &mut model_construction)
            || points.len() != order as usize
            || multiple != FpPoint::Infinity
            || (2..order).any(|divisor| order % divisor == 0)
        {
            return Err(
                "rational-section obstruction fixture failed its exact-order certificate".into(),
            );
        }
        obstructions.push(ObstructionCertificate {
            curve: format!("E/F_{prime}:y^2=x^3+{a4}*x+{a6}"),
            subgroup_order: order,
            generator: generator.to_string(),
            rational_global_section_exists: false,
            reason: "Mazur: cyclic rational torsion on E/Q has order 1..10 or 12".into(),
        });
    }

    let mut cold_total = model_construction.clone();
    cold_total.add_assign(&transport);
    cold_total.add_assign(&destination);
    cold_total.add_assign(&return_map);
    Ok(FrozenCertificate {
        schema: "neron-nodal-certificate/v2".into(),
        global_curve: "y^2-y=x^3-x^2 over Q".into(),
        global_discriminant: discriminant.to_string(),
        global_c4: c4.to_string(),
        source_prime: 5,
        auxiliary_prime: 11,
        source_group_order: source_points.len(),
        global_generator_order: 5,
        special_node: nodal.node.to_string(),
        tangent_slopes: [nodal.tangent_slopes.0, nodal.tangent_slopes.1],
        torus_generator,
        torus_generator_order: 5,
        homomorphism_pairs,
        inverse_round_trips,
        targets,
        obstructions,
        model_construction,
        transport,
        destination,
        return_map,
        cold_total,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frozen_global_and_nodal_map_certifies() {
        let certificate = run_frozen_certificate().unwrap();
        assert_eq!(certificate.global_discriminant, "-11");
        assert_eq!(certificate.global_c4, "16");
        assert_eq!(certificate.source_group_order, 5);
        assert_eq!(certificate.special_node, "(8,6)");
        assert_eq!(certificate.tangent_slopes, [1, 10]);
        assert_eq!(certificate.torus_generator, 3);
        assert_eq!(certificate.homomorphism_pairs, 25);
        assert_eq!(certificate.inverse_round_trips, 5);
        assert_eq!(certificate.targets.len(), 4);
        let images: Vec<u64> = certificate
            .targets
            .iter()
            .map(|row| row.torus_target)
            .collect();
        assert_eq!(images, [3, 9, 5, 4]);
        assert!(certificate.targets.iter().all(|row| row.source_replay));
        assert!(certificate
            .obstructions
            .iter()
            .all(|row| !row.rational_global_section_exists));
    }

    #[test]
    fn deterministic_mathematical_payload_replays() {
        let first = run_frozen_certificate().unwrap();
        let second = run_frozen_certificate().unwrap();
        assert_eq!(
            serde_json::to_vec(&first).unwrap(),
            serde_json::to_vec(&second).unwrap()
        );
    }

    #[test]
    fn exact_global_multiples_match_tate_normal_form() {
        let curve = GlobalCurve::new(0, -1, -1, 0, 0);
        let generator = GlobalPoint::integer(0, 0);
        let mut work = StageCost::default();
        let expected = [
            GlobalPoint::Infinity,
            GlobalPoint::integer(0, 0),
            GlobalPoint::integer(1, 1),
            GlobalPoint::integer(1, 0),
            GlobalPoint::integer(0, 1),
        ];
        for (scalar, expected) in expected.iter().enumerate() {
            assert_eq!(
                curve
                    .scalar_mul(scalar as u64, &generator, &mut work)
                    .unwrap(),
                *expected
            );
        }
        assert_eq!(curve.neg(&expected[1], &mut work), expected[4]);
        let finite = curve.reduce(&FpField::new(5).unwrap());
        let finite_generator = expected[1].reduce(&finite.field, &mut work).unwrap();
        let finite_order_four = expected[4].reduce(&finite.field, &mut work).unwrap();
        assert_eq!(finite.neg(&finite_generator, &mut work), finite_order_four);
    }

    #[test]
    fn wrong_torus_target_and_singular_point_are_rejected() {
        let certificate = run_frozen_certificate().unwrap();
        let curve = GlobalCurve::new(0, -1, -1, 0, 0);
        let auxiliary = FpField::new(11).unwrap();
        let mut work = StageCost::default();
        let nodal = NodalModel::new(curve.reduce(&auxiliary), &mut work).unwrap();
        let generator = certificate.torus_generator;
        assert!(bounded_destination_dlog(&nodal, generator, 2, 5, &mut work).is_err());
        assert!(nodal.torus_forward(&nodal.node, &mut work).is_err());
        assert!(nodal
            .add_smooth(&nodal.node, &FpPoint::Infinity, &mut work)
            .is_err());
        assert!(nodal.torus_inverse(0, &mut work).is_err());
    }

    #[test]
    fn wrong_coordinate_target_cannot_use_a_section() {
        let curve = GlobalCurve::new(0, -1, -1, 0, 0);
        let source = FpField::new(5).unwrap();
        let auxiliary = FpField::new(11).unwrap();
        let mut work = StageCost::default();
        let source_curve = curve.reduce(&source);
        let nodal = NodalModel::new(curve.reduce(&auxiliary), &mut work).unwrap();
        let generator = GlobalPoint::integer(0, 0);
        let special = generator.reduce(&auxiliary, &mut work).unwrap();
        let sections = vec![Section {
            source: generator.reduce(&source, &mut work).unwrap(),
            torus: nodal.torus_forward(&special, &mut work).unwrap(),
            global: generator.clone(),
            special,
        }];
        let off_subgroup = FpPoint::Affine { x: 2, y: 0 };
        assert!(!source_curve.on_curve(&off_subgroup, &mut work));
        assert!(coordinate_transport(&off_subgroup, &sections, &mut work).is_err());
    }

    #[test]
    fn operation_ledger_reconciles_reduction_pow_and_negation() {
        let curve = GlobalCurve::new(0, -1, -1, 0, 0);
        let point = GlobalPoint::integer(1, 1);
        let field = FpField::new(11).unwrap();

        let mut reduction_work = StageCost::default();
        for _ in 0..50 {
            point.reduce(&field, &mut reduction_work).unwrap();
        }
        assert_eq!(reduction_work.field_multiplications, 100);
        assert_eq!(reduction_work.field_inversions, 100);

        let mut order_work = StageCost::default();
        assert_eq!(field.pow(3, 5, &mut order_work), 1);
        assert_eq!(order_work.field_multiplications, 4);
        assert_eq!(order_work.field_inversions, 0);

        let mut negation_work = StageCost::default();
        assert_eq!(
            curve.neg(&point, &mut negation_work),
            GlobalPoint::integer(1, 0)
        );
        assert_eq!(negation_work.rational_group_operations, 1);
        let finite_curve = curve.reduce(&field);
        let finite_point = FpPoint::Affine { x: 1, y: 1 };
        assert_eq!(
            finite_curve.neg(&finite_point, &mut negation_work),
            FpPoint::Affine { x: 1, y: 0 }
        );
        assert_eq!(negation_work.finite_group_operations, 1);
        assert_eq!(negation_work.field_multiplications, 1);
    }

    #[test]
    fn cold_total_reconciles_exactly_with_the_four_stage_ledgers() {
        let certificate = run_frozen_certificate().unwrap();
        assert_eq!(certificate.schema, "neron-nodal-certificate/v2");
        let mut cold = certificate.model_construction.clone();
        cold.add_assign(&certificate.transport);
        cold.add_assign(&certificate.destination);
        cold.add_assign(&certificate.return_map);
        assert_eq!(cold, certificate.cold_total);
    }

    #[test]
    fn source_and_special_group_laws_cover_every_pair() {
        let certificate = run_frozen_certificate().unwrap();
        assert_eq!(certificate.homomorphism_pairs, 25);
        assert_eq!(
            certificate
                .targets
                .iter()
                .map(|row| row.recovered_scalar)
                .collect::<Vec<_>>(),
            [1, 2, 3, 4]
        );
        assert!(certificate.cold_total.field_inversions > 0);
        assert!(certificate.cold_total.rational_group_operations > 0);
        assert!(certificate.cold_total.finite_group_operations > 0);
        assert!(certificate.cold_total.torus_multiplications > 0);
    }
}
