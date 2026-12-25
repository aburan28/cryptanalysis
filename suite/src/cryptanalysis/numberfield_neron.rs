//! Exact quadratic-field Néron degeneration certificates on the frozen X_1(13) family.
//!
//! Destination finite-field DLP and the section-table scan are charged. This is
//! a correctness instrument, not a performance or sub-rho claim.

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, ToPrimitive, Zero};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

#[derive(Clone, Debug, Default, Eq, PartialEq, Serialize)]
pub struct StageCost {
    pub number_field_group_operations: u64,
    pub number_field_multiplications: u64,
    pub number_field_inversions: u64,
    pub finite_group_operations: u64,
    pub residue_multiplications: u64,
    pub residue_inversions: u64,
    pub torus_multiplications: u64,
    pub equality_checks: u64,
    pub certificate_checks: u64,
}

impl StageCost {
    fn add_assign(&mut self, other: &Self) {
        self.number_field_group_operations += other.number_field_group_operations;
        self.number_field_multiplications += other.number_field_multiplications;
        self.number_field_inversions += other.number_field_inversions;
        self.finite_group_operations += other.finite_group_operations;
        self.residue_multiplications += other.residue_multiplications;
        self.residue_inversions += other.residue_inversions;
        self.torus_multiplications += other.torus_multiplications;
        self.equality_checks += other.equality_checks;
        self.certificate_checks += other.certificate_checks;
    }
}

fn rational(value: i64) -> BigRational {
    BigRational::from_integer(BigInt::from(value))
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Quadratic {
    d: i64,
    a: BigRational,
    b: BigRational,
}

impl Quadratic {
    fn new(d: i64, a: BigRational, b: BigRational) -> Self {
        Self { d, a, b }
    }

    fn rational(d: i64, value: BigRational) -> Self {
        Self::new(d, value, BigRational::zero())
    }

    fn integer(d: i64, value: i64) -> Self {
        Self::rational(d, rational(value))
    }

    fn zero(d: i64) -> Self {
        Self::integer(d, 0)
    }

    fn is_zero(&self) -> bool {
        self.a.is_zero() && self.b.is_zero()
    }

    fn add(&self, other: &Self) -> Self {
        assert_eq!(self.d, other.d);
        Self::new(self.d, &self.a + &other.a, &self.b + &other.b)
    }

    fn neg(&self) -> Self {
        Self::new(self.d, -&self.a, -&self.b)
    }

    fn sub(&self, other: &Self) -> Self {
        self.add(&other.neg())
    }

    fn scale(&self, value: BigRational, work: &mut StageCost) -> Self {
        work.number_field_multiplications += 1;
        Self::new(self.d, &self.a * &value, &self.b * value)
    }

    fn mul(&self, other: &Self, work: &mut StageCost) -> Self {
        assert_eq!(self.d, other.d);
        work.number_field_multiplications += 1;
        let real = &self.a * &other.a + rational(self.d) * &self.b * &other.b;
        let surd = &self.a * &other.b + &self.b * &other.a;
        Self::new(self.d, real, surd)
    }

    fn inv(&self, work: &mut StageCost) -> Result<Self, String> {
        work.number_field_inversions += 1;
        if self.is_zero() {
            return Err("zero has no quadratic-field inverse".into());
        }
        let norm = &self.a * &self.a - rational(self.d) * &self.b * &self.b;
        if norm.is_zero() {
            return Err("non-squarefree representation has a zero norm".into());
        }
        Ok(Self::new(self.d, &self.a / &norm, -&self.b / norm))
    }

    fn div(&self, other: &Self, work: &mut StageCost) -> Result<Self, String> {
        Ok(self.mul(&other.inv(work)?, work))
    }

    fn display(&self) -> String {
        format!("({})+({})*sqrt({})", self.a, self.b, self.d)
    }
}

#[derive(Clone, Debug)]
struct Candidate {
    numerator: i64,
    denominator: i64,
    d: i64,
    s: Quadratic,
    curve: GlobalCurve,
    discriminant: Quadratic,
    c4: Quadratic,
}

impl Candidate {
    fn polynomial(t: &BigRational) -> BigRational {
        let t2 = t * t;
        let t3 = &t2 * t;
        let t4 = &t3 * t;
        let t5 = &t4 * t;
        let t6 = &t5 * t;
        &t6 - rational(2) * &t5 + &t4 - rational(2) * &t3 + rational(6) * &t2 - rational(4) * t
            + rational(1)
    }

    fn squarefree_parts(value: &BigRational) -> Result<(i64, BigRational), String> {
        let numerator = value
            .numer()
            .to_i64()
            .ok_or_else(|| "frozen numerator exceeds i64".to_string())?;
        let denominator = value
            .denom()
            .to_i64()
            .ok_or_else(|| "frozen denominator exceeds i64".to_string())?;
        if numerator == 0 || denominator <= 0 {
            return Err("X_1(13) polynomial must be positive in its reduced denominator".into());
        }
        fn split_square(mut value: i64) -> (i64, i64) {
            let sign = if value < 0 { -1 } else { 1 };
            value = value.abs();
            let mut squarefree = 1i64;
            let mut square = 1i64;
            let mut divisor = 2i64;
            while divisor * divisor <= value {
                if value % divisor == 0 {
                    let mut exponent = 0;
                    while value % divisor == 0 {
                        value /= divisor;
                        exponent += 1;
                    }
                    if exponent % 2 == 1 {
                        squarefree *= divisor;
                    }
                    square *= divisor.pow((exponent / 2) as u32);
                }
                divisor += 1;
            }
            if value > 1 {
                squarefree *= value;
            }
            (sign * squarefree, square)
        }
        let (numerator_sf, numerator_square) = split_square(numerator);
        let (denominator_sf, denominator_square) = split_square(denominator);
        let d = numerator_sf
            .checked_mul(denominator_sf)
            .ok_or_else(|| "squarefree discriminant overflow".to_string())?;
        let q = BigRational::new(
            BigInt::from(numerator_square),
            BigInt::from(denominator_sf) * BigInt::from(denominator_square),
        );
        Ok((d, q))
    }

    fn new(numerator: i64, denominator: i64, work: &mut StageCost) -> Result<Self, String> {
        let t = BigRational::new(BigInt::from(numerator), BigInt::from(denominator));
        let f = Self::polynomial(&t);
        let (d, q) = Self::squarefree_parts(&f)?;
        if d == 1 {
            return Err("s is rational".into());
        }
        let s = Quadratic::new(d, BigRational::zero(), q);
        let two = rational(2);
        let t2 = &t * &t;
        let t3 = &t2 * &t;
        let t4 = &t3 * &t;
        let t5 = &t4 * &t;
        let t6 = &t5 * &t;
        let t7 = &t6 * &t;
        let t8 = &t7 * &t;
        let tm1 = &t - rational(1);
        let tm1_squared = &tm1 * &tm1;
        let a_s = &tm1_squared * (&t2 + &t - rational(1));
        let a_plain =
            -&t7 + rational(2) * &t6 + rational(3) * &t5 - rational(2) * &t4 - rational(5) * &t3
                + rational(9) * &t2
                - rational(5) * &t
                + rational(1);
        let a = Quadratic::new(d, &a_plain / &two, &(&a_s * &s.b) / &two);
        let b_s = &t5 + rational(2) * &t4 - rational(5) * &t2 + rational(4) * &t - rational(1);
        let b_plain = -&t8 - &t7 + rational(4) * &t6 + rational(2) * &t5 + &t4 - rational(13) * &t3
            + rational(14) * &t2
            - rational(6) * &t
            + rational(1);
        let b_real = &t * &tm1_squared * &b_plain;
        let b_surd = &t * &tm1_squared * &b_s * &s.b;
        let b = Quadratic::new(d, &b_real / &two, &b_surd / two);
        let c = b.scale(t5, work);
        let curve = GlobalCurve {
            a1: a,
            a2: b,
            a3: c,
            a4: Quadratic::zero(d),
            a6: Quadratic::zero(d),
        };
        let (discriminant, c4) = curve.invariants(work);
        if discriminant.is_zero() {
            return Err("singular family member".into());
        }
        Ok(Self {
            numerator,
            denominator,
            d,
            s,
            curve,
            discriminant,
            c4,
        })
    }

    fn name(&self) -> String {
        format!("t={}/{},D={}", self.numerator, self.denominator, self.d)
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum GlobalPoint {
    Infinity,
    Affine(Quadratic, Quadratic),
}

impl GlobalPoint {
    fn integer(d: i64, x: i64, y: i64) -> Self {
        Self::Affine(Quadratic::integer(d, x), Quadratic::integer(d, y))
    }

    fn reduce(&self, residue: &Residue, work: &mut StageCost) -> Result<FpPoint, String> {
        match self {
            Self::Infinity => Ok(FpPoint::Infinity),
            Self::Affine(x, y) => Ok(FpPoint::Affine {
                x: residue.reduce(x, work)?,
                y: residue.reduce(y, work)?,
            }),
        }
    }

    fn display(&self) -> String {
        match self {
            Self::Infinity => "O".into(),
            Self::Affine(x, y) => format!("({}, {})", x.display(), y.display()),
        }
    }
}

#[derive(Clone, Debug)]
struct GlobalCurve {
    a1: Quadratic,
    a2: Quadratic,
    a3: Quadratic,
    a4: Quadratic,
    a6: Quadratic,
}

impl GlobalCurve {
    fn on_curve(&self, point: &GlobalPoint, work: &mut StageCost) -> bool {
        match point {
            GlobalPoint::Infinity => true,
            GlobalPoint::Affine(x, y) => {
                let left = y
                    .mul(y, work)
                    .add(&self.a1.mul(x, work).mul(y, work))
                    .add(&self.a3.mul(y, work));
                let right = x
                    .mul(x, work)
                    .mul(x, work)
                    .add(&self.a2.mul(x, work).mul(x, work))
                    .add(&self.a4.mul(x, work))
                    .add(&self.a6);
                left == right
            }
        }
    }

    fn neg(&self, point: &GlobalPoint, work: &mut StageCost) -> GlobalPoint {
        work.number_field_group_operations += 1;
        match point {
            GlobalPoint::Infinity => GlobalPoint::Infinity,
            GlobalPoint::Affine(x, y) => {
                GlobalPoint::Affine(x.clone(), y.neg().sub(&self.a1.mul(x, work)).sub(&self.a3))
            }
        }
    }

    fn add(
        &self,
        left: &GlobalPoint,
        right: &GlobalPoint,
        work: &mut StageCost,
    ) -> Result<GlobalPoint, String> {
        work.number_field_group_operations += 1;
        if !self.on_curve(left, work) || !self.on_curve(right, work) {
            return Err("global group input is off the curve".into());
        }
        match (left, right) {
            (GlobalPoint::Infinity, other) | (other, GlobalPoint::Infinity) => Ok(other.clone()),
            (GlobalPoint::Affine(x1, y1), GlobalPoint::Affine(x2, y2)) => {
                if x1 == x2
                    && y1
                        .add(y2)
                        .add(&self.a1.mul(x1, work))
                        .add(&self.a3)
                        .is_zero()
                {
                    return Ok(GlobalPoint::Infinity);
                }
                let lambda = if left == right {
                    let denominator = y1
                        .scale(rational(2), work)
                        .add(&self.a1.mul(x1, work))
                        .add(&self.a3);
                    if denominator.is_zero() {
                        return Ok(GlobalPoint::Infinity);
                    }
                    let numerator = x1
                        .mul(x1, work)
                        .scale(rational(3), work)
                        .add(&self.a2.mul(x1, work).scale(rational(2), work))
                        .add(&self.a4)
                        .sub(&self.a1.mul(y1, work));
                    numerator.div(&denominator, work)?
                } else {
                    if x1 == x2 {
                        return Err("equal-x global points are neither equal nor inverse".into());
                    }
                    y2.sub(y1).div(&x2.sub(x1), work)?
                };
                let nu = y1.sub(&lambda.mul(x1, work));
                let x3 = lambda
                    .mul(&lambda, work)
                    .add(&self.a1.mul(&lambda, work))
                    .sub(&self.a2)
                    .sub(x1)
                    .sub(x2);
                let y3 = lambda
                    .add(&self.a1)
                    .mul(&x3, work)
                    .neg()
                    .sub(&nu)
                    .sub(&self.a3);
                let result = GlobalPoint::Affine(x3, y3);
                if !self.on_curve(&result, work) {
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

    fn invariants(&self, work: &mut StageCost) -> (Quadratic, Quadratic) {
        let b2 = self
            .a1
            .mul(&self.a1, work)
            .add(&self.a2.scale(rational(4), work));
        let b4 = self
            .a4
            .scale(rational(2), work)
            .add(&self.a1.mul(&self.a3, work));
        let b6 = self
            .a3
            .mul(&self.a3, work)
            .add(&self.a6.scale(rational(4), work));
        let b8 = self
            .a1
            .mul(&self.a1, work)
            .mul(&self.a6, work)
            .add(&self.a2.scale(rational(4), work).mul(&self.a6, work))
            .sub(&self.a1.mul(&self.a3, work).mul(&self.a4, work))
            .add(&self.a2.mul(&self.a3, work).mul(&self.a3, work))
            .sub(&self.a4.mul(&self.a4, work));
        let c4 = b2.mul(&b2, work).sub(&b4.scale(rational(24), work));
        let discriminant = b2
            .mul(&b2, work)
            .mul(&b8, work)
            .neg()
            .sub(&b4.scale(rational(8), work).mul(&b4, work).mul(&b4, work))
            .sub(&b6.scale(rational(27), work).mul(&b6, work))
            .add(&b2.scale(rational(9), work).mul(&b4, work).mul(&b6, work));
        (discriminant, c4)
    }

    fn reduce(&self, residue: &Residue, work: &mut StageCost) -> Result<FpCurve, String> {
        Ok(FpCurve {
            field: residue.field(),
            a1: residue.reduce(&self.a1, work)?,
            a2: residue.reduce(&self.a2, work)?,
            a3: residue.reduce(&self.a3, work)?,
            a4: residue.reduce(&self.a4, work)?,
            a6: residue.reduce(&self.a6, work)?,
        })
    }
}

#[derive(Clone, Debug)]
struct FpField {
    p: u64,
}

impl FpField {
    fn new(p: u64) -> Result<Self, String> {
        if p < 3 {
            return Err("frozen residue moduli are at least three".into());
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
        work.residue_multiplications += 1;
        ((left as u128 * right as u128) % self.p as u128) as u64
    }

    fn inv(&self, value: u64, work: &mut StageCost) -> Result<u64, String> {
        work.residue_inversions += 1;
        if value == 0 {
            return Err("zero has no residue inverse".into());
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
            return Err("residue inverse does not exist".into());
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

#[derive(Clone, Debug)]
struct Residue {
    d: i64,
    modulus: u64,
    root: u64,
}

impl Residue {
    fn new(d: i64, modulus: u64, root: u64, work: &mut StageCost) -> Result<Self, String> {
        let field = FpField::new(modulus)?;
        let expected = field.reduce_integer(&BigInt::from(d));
        work.residue_multiplications += 1;
        work.certificate_checks += 1;
        let actual = ((root as u128 * root as u128) % modulus as u128) as u64;
        if actual != expected {
            return Err("root does not define the declared quadratic residue map".into());
        }
        Ok(Self { d, modulus, root })
    }

    fn field(&self) -> FpField {
        FpField { p: self.modulus }
    }

    fn reduce(&self, value: &Quadratic, work: &mut StageCost) -> Result<u64, String> {
        if value.d != self.d {
            return Err("quadratic-field identity mismatch".into());
        }
        let field = self.field();
        let real = field.reduce_rational(&value.a, work)?;
        let surd = field.reduce_rational(&value.b, work)?;
        Ok(field.add(real, field.mul(surd, self.root, work)))
    }
}

fn is_prime(value: u64) -> bool {
    if value < 2 {
        return false;
    }
    if value % 2 == 0 {
        return value == 2;
    }
    let mut divisor = 3u64;
    while divisor * divisor <= value {
        if value % divisor == 0 {
            return false;
        }
        divisor += 2;
    }
    true
}

fn split_roots(d: i64, prime: u64, work: &mut StageCost) -> Vec<u64> {
    if !is_prime(prime) {
        return Vec::new();
    }
    let modulus = BigInt::from(prime);
    let expected = BigInt::from(d).mod_floor(&modulus).to_u64().unwrap();
    work.certificate_checks += 1;
    if expected == 0 {
        return Vec::new();
    }
    let roots: Vec<u64> = (0..prime)
        .filter(|root| {
            work.residue_multiplications += 1;
            work.certificate_checks += 1;
            ((root * root) % prime) == expected
        })
        .collect();
    if roots.len() == 2 {
        roots
    } else {
        Vec::new()
    }
}

fn hensel_root(d: i64, prime: u64, root: u64, work: &mut StageCost) -> Result<u64, String> {
    let modulus = prime * prime;
    let expected = BigInt::from(d)
        .mod_floor(&BigInt::from(modulus))
        .to_u64()
        .unwrap();
    (0..prime)
        .map(|lift| root + lift * prime)
        .find(|candidate| {
            work.residue_multiplications += 1;
            work.certificate_checks += 1;
            ((candidate * candidate) % modulus) == expected
        })
        .ok_or_else(|| "split root failed its Hensel lift".into())
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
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
                if x1 == x2 && f.add(f.add(y1, y2), f.add(f.mul(self.a1, x1, work), self.a3)) == 0 {
                    return Ok(FpPoint::Infinity);
                }
                let lambda = if left == right {
                    let denominator =
                        f.add(f.add(f.mul(2, y1, work), f.mul(self.a1, x1, work)), self.a3);
                    if denominator == 0 {
                        return Ok(FpPoint::Infinity);
                    }
                    let numerator = f.sub(
                        f.add(
                            f.add(
                                f.mul(3, f.mul(x1, x1, work), work),
                                f.mul(2, f.mul(self.a2, x1, work), work),
                            ),
                            self.a4,
                        ),
                        f.mul(self.a1, y1, work),
                    );
                    f.mul(numerator, f.inv(denominator, work)?, work)
                } else {
                    if x1 == x2 {
                        return Err("equal-x finite points are neither equal nor inverse".into());
                    }
                    f.mul(f.sub(y2, y1), f.inv(f.sub(x2, x1), work)?, work)
                };
                let nu = f.sub(y1, f.mul(lambda, x1, work));
                let x3 = f.sub(
                    f.sub(
                        f.add(f.mul(lambda, lambda, work), f.mul(self.a1, lambda, work)),
                        f.add(x1, x2),
                    ),
                    self.a2,
                );
                let y3 = f.sub(
                    f.sub(f.neg(f.mul(f.add(lambda, self.a1), x3, work)), nu),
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
        for slope in 0..f.p {
            work.certificate_checks += 1;
            let tangent = f.add(
                f.add(quadratic_x2, f.mul(curve.a1, slope, work)),
                f.mul(slope, slope, work),
            );
            if tangent == 0 {
                slopes.push(slope);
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
        let slope = f.mul(f.sub(y, k), f.inv(translated_x, work)?, work);
        let (s1, s2) = self.tangent_slopes;
        let numerator = f.sub(slope, s1);
        let denominator = f.sub(slope, s2);
        if numerator == 0 || denominator == 0 {
            return Err("smooth point maps to a nodal tangent branch".into());
        }
        Ok(f.mul(numerator, f.inv(denominator, work)?, work))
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
        let slope = f.mul(
            f.sub(s1, f.mul(value, s2, work)),
            f.inv(f.sub(1, value), work)?,
            work,
        );
        let FpPoint::Affine { x: h, y: k } = self.node else {
            unreachable!()
        };
        let quadratic_x2 = f.sub(f.neg(f.mul(3, h, work)), self.curve.a2);
        let quadratic = f.add(
            quadratic_x2,
            f.add(f.mul(self.curve.a1, slope, work), f.mul(slope, slope, work)),
        );
        let x_local = quadratic;
        let y_local = f.mul(slope, x_local, work);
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
pub struct SourceSpec {
    pub prime: u64,
    pub root: u64,
    pub group_order: usize,
    pub trace: i64,
}

#[derive(Clone, Debug, Serialize)]
pub struct AuxiliarySpec {
    pub prime: u64,
    pub root: u64,
    pub node: String,
    pub tangent_slopes: [u64; 2],
    pub torus_generator: u64,
}

#[derive(Clone, Debug, Serialize)]
pub struct SearchRow {
    pub parameter: String,
    pub d: Option<i64>,
    pub status: String,
    pub sources: Vec<SourceSpec>,
    pub auxiliary_primes: Vec<AuxiliarySpec>,
    pub compatible_pairs: usize,
}

#[derive(Clone, Debug, Serialize)]
pub struct SearchSummary {
    pub reduced_parameters_enumerated: usize,
    pub quadratic_models_constructed: usize,
    pub rows: Vec<SearchRow>,
    pub rejection_counts: BTreeMap<String, u64>,
    pub cost: StageCost,
}

#[derive(Clone, Debug)]
struct Selection {
    candidate: Candidate,
    source: SourceSpec,
    auxiliary: AuxiliarySpec,
}

#[derive(Clone, Debug)]
struct SearchResult {
    summary: SearchSummary,
    selected: Option<Selection>,
}

fn increment(reasons: &mut BTreeMap<String, u64>, reason: &str) {
    *reasons.entry(reason.into()).or_default() += 1;
}

fn global_multiples(
    candidate: &Candidate,
    work: &mut StageCost,
) -> Result<Vec<GlobalPoint>, String> {
    let generator = GlobalPoint::integer(candidate.d, 0, 0);
    work.certificate_checks += 1;
    if !candidate.curve.on_curve(&generator, work) {
        return Err("global generator is off the curve".into());
    }
    let mut multiples = vec![GlobalPoint::Infinity];
    let mut current = GlobalPoint::Infinity;
    for _ in 1..13 {
        current = candidate.curve.add(&current, &generator, work)?;
        work.equality_checks += 1;
        if current == GlobalPoint::Infinity {
            return Err("global generator has order smaller than 13".into());
        }
        multiples.push(current.clone());
    }
    work.equality_checks += 2;
    if candidate.curve.add(&current, &generator, work)? != GlobalPoint::Infinity
        || candidate.curve.scalar_mul(13, &generator, work)? != GlobalPoint::Infinity
    {
        return Err("global generator is not annihilated by 13".into());
    }
    Ok(multiples)
}

fn screen_source(
    candidate: &Candidate,
    multiples: &[GlobalPoint],
    prime: u64,
    root: u64,
    work: &mut StageCost,
) -> Result<SourceSpec, String> {
    let mut work = &mut *work;
    let residue = Residue::new(candidate.d, prime, root, &mut work)?;
    if residue.reduce(&candidate.discriminant, &mut work)? == 0 {
        return Err("source_bad_reduction".into());
    }
    let curve = candidate.curve.reduce(&residue, &mut work)?;
    let points = curve.enumerate_points(&mut work);
    let trace = prime as i64 + 1 - points.len() as i64;
    if trace.rem_euclid(prime as i64) == 0 {
        return Err("source_supersingular_or_anomalous_trace".into());
    }
    let reduced: Result<Vec<FpPoint>, String> = multiples
        .iter()
        .map(|point| point.reduce(&residue, &mut work))
        .collect();
    let reduced = reduced?;
    if reduced.iter().collect::<BTreeSet<_>>().len() != 13 {
        return Err("source_section_not_injective".into());
    }
    if reduced
        .iter()
        .any(|point| !curve.on_curve(point, &mut work))
    {
        return Err("source_section_off_curve".into());
    }
    Ok(SourceSpec {
        prime,
        root,
        group_order: points.len(),
        trace,
    })
}

fn screen_auxiliary(
    candidate: &Candidate,
    multiples: &[GlobalPoint],
    prime: u64,
    root: u64,
    work: &mut StageCost,
) -> Result<AuxiliarySpec, String> {
    let mut work = &mut *work;
    let residue = Residue::new(candidate.d, prime, root, &mut work)?;
    let delta = residue.reduce(&candidate.discriminant, &mut work)?;
    if delta != 0 {
        return Err("auxiliary_good_reduction".into());
    }
    if residue.reduce(&candidate.c4, &mut work)? == 0 {
        return Err("auxiliary_not_multiplicative_c4".into());
    }
    let lifted = Residue::new(
        candidate.d,
        prime * prime,
        hensel_root(candidate.d, prime, root, &mut work)?,
        &mut work,
    )?;
    if lifted.reduce(&candidate.discriminant, &mut work)? == 0 {
        return Err("auxiliary_discriminant_valuation_not_one".into());
    }
    let nodal = NodalModel::new(candidate.curve.reduce(&residue, &mut work)?, &mut work)?;
    let reduced: Result<Vec<FpPoint>, String> = multiples
        .iter()
        .map(|point| point.reduce(&residue, &mut work))
        .collect();
    let reduced = reduced?;
    let torus: Result<Vec<u64>, String> = reduced
        .iter()
        .map(|point| nodal.torus_forward(point, &mut work))
        .collect();
    let torus = torus?;
    if torus[1] == 1 || residue.field().pow(torus[1], 13, &mut work) != 1 {
        return Err("auxiliary_section_image_not_order_13".into());
    }
    if torus.iter().collect::<BTreeSet<_>>().len() != 13 || (prime - 1) % 13 != 0 {
        return Err("auxiliary_torus_order_incompatible".into());
    }
    Ok(AuxiliarySpec {
        prime,
        root,
        node: nodal.node.to_string(),
        tangent_slopes: [nodal.tangent_slopes.0, nodal.tangent_slopes.1],
        torus_generator: torus[1],
    })
}

fn search_frozen_family() -> Result<SearchResult, String> {
    let mut summary = SearchSummary {
        reduced_parameters_enumerated: 0,
        quadratic_models_constructed: 0,
        rows: Vec::new(),
        rejection_counts: BTreeMap::new(),
        cost: StageCost::default(),
    };
    for denominator in 1..=4i64 {
        for numerator in -4..=4i64 {
            if numerator == 0
                || numerator == denominator
                || !BigInt::from(numerator)
                    .gcd(&BigInt::from(denominator))
                    .is_one()
            {
                continue;
            }
            summary.reduced_parameters_enumerated += 1;
            let candidate = match Candidate::new(numerator, denominator, &mut summary.cost) {
                Ok(candidate) => candidate,
                Err(reason) => {
                    increment(
                        &mut summary.rejection_counts,
                        "parameter_not_quadratic_or_singular",
                    );
                    summary.rows.push(SearchRow {
                        parameter: format!("{numerator}/{denominator}"),
                        d: None,
                        status: reason,
                        sources: Vec::new(),
                        auxiliary_primes: Vec::new(),
                        compatible_pairs: 0,
                    });
                    continue;
                }
            };
            summary.quadratic_models_constructed += 1;
            let multiples = match global_multiples(&candidate, &mut summary.cost) {
                Ok(multiples) => multiples,
                Err(reason) => {
                    increment(&mut summary.rejection_counts, "global_order_13_failed");
                    summary.rows.push(SearchRow {
                        parameter: candidate.name(),
                        d: Some(candidate.d),
                        status: reason,
                        sources: Vec::new(),
                        auxiliary_primes: Vec::new(),
                        compatible_pairs: 0,
                    });
                    continue;
                }
            };
            let mut sources = Vec::new();
            for prime in (3..=97u64).filter(|prime| is_prime(*prime)) {
                let roots = split_roots(candidate.d, prime, &mut summary.cost);
                if roots.is_empty() {
                    increment(&mut summary.rejection_counts, "source_prime_not_split");
                    continue;
                }
                for root in roots {
                    match screen_source(&candidate, &multiples, prime, root, &mut summary.cost) {
                        Ok(source) => sources.push(source),
                        Err(reason) => increment(&mut summary.rejection_counts, &reason),
                    }
                }
            }
            let mut auxiliary_primes = Vec::new();
            for prime in (3..=199u64).filter(|prime| is_prime(*prime)) {
                let roots = split_roots(candidate.d, prime, &mut summary.cost);
                if roots.is_empty() {
                    increment(&mut summary.rejection_counts, "auxiliary_prime_not_split");
                    continue;
                }
                for root in roots {
                    match screen_auxiliary(&candidate, &multiples, prime, root, &mut summary.cost) {
                        Ok(auxiliary) => auxiliary_primes.push(auxiliary),
                        Err(reason) => increment(&mut summary.rejection_counts, &reason),
                    }
                }
            }
            let compatible_pairs = sources
                .iter()
                .flat_map(|source| {
                    auxiliary_primes
                        .iter()
                        .map(move |auxiliary| (source, auxiliary))
                })
                .filter(|(source, auxiliary)| source.prime != auxiliary.prime)
                .count();
            summary.rows.push(SearchRow {
                parameter: candidate.name(),
                d: Some(candidate.d),
                status: "global_order_13_certified".into(),
                sources: sources.clone(),
                auxiliary_primes: auxiliary_primes.clone(),
                compatible_pairs,
            });
            if compatible_pairs != 0 {
                if let Some((source, auxiliary)) = sources
                    .iter()
                    .flat_map(|source| {
                        auxiliary_primes
                            .iter()
                            .map(move |auxiliary| (source, auxiliary))
                    })
                    .find(|(source, auxiliary)| source.prime != auxiliary.prime)
                {
                    return Ok(SearchResult {
                        summary,
                        selected: Some(Selection {
                            candidate,
                            source: source.clone(),
                            auxiliary: auxiliary.clone(),
                        }),
                    });
                }
            }
        }
    }
    Ok(SearchResult {
        summary,
        selected: None,
    })
}

#[derive(Clone, Debug, Serialize)]
pub struct SectionCertificate {
    pub scalar: u64,
    pub global_point: String,
    pub source_point: String,
    pub special_point: String,
    pub torus_image: u64,
}

#[derive(Clone, Debug, Serialize)]
pub struct TargetCertificate {
    pub target: String,
    pub torus_target: u64,
    pub recovered_scalar: u64,
    pub source_replay: bool,
    pub transport: StageCost,
    pub destination: StageCost,
    pub return_map: StageCost,
}

#[derive(Clone, Debug, Serialize)]
pub struct ControlCertificate {
    pub wrong_section_rejected: bool,
    pub duplicate_section_rejected: bool,
    pub non_split_prime: u64,
    pub non_split_rejected: bool,
    pub non_torsion_curve: String,
    pub non_torsion_reduction_orders: Vec<u64>,
    pub non_torsion_order_gcd: u64,
    pub nonsplit_node_rejected: bool,
    pub cuspidal_node_rejected: bool,
    pub wrong_torus_target_rejected: bool,
    pub singular_node_rejected: bool,
    pub wrong_return_rejected: bool,
}

#[derive(Clone, Debug, Serialize)]
pub struct PositiveCertificate {
    pub parameter: String,
    pub field: String,
    pub global_curve: String,
    pub global_generator: String,
    pub global_s: String,
    pub global_discriminant: String,
    pub global_c4: String,
    pub source: SourceSpec,
    pub auxiliary: AuxiliarySpec,
    pub source_ordinary: bool,
    pub global_generator_order: u64,
    pub torus_generator_order: u64,
    pub homomorphism_pairs: usize,
    pub reduction_homomorphism_pairs: usize,
    pub inverse_round_trips: usize,
    pub sections: Vec<SectionCertificate>,
    pub targets: Vec<TargetCertificate>,
    pub controls: ControlCertificate,
    pub model_construction: StageCost,
    pub transport: StageCost,
    pub destination: StageCost,
    pub return_map: StageCost,
    pub cold_total: StageCost,
}

#[derive(Clone, Debug, Serialize)]
pub struct FrozenCertificate {
    pub schema: String,
    pub protocol: String,
    pub decision: String,
    pub destination_dlp_disclosure: String,
    pub performance_claim: bool,
    pub search: SearchSummary,
    pub positive: Option<PositiveCertificate>,
    pub bounded_scope_obstruction: Option<String>,
}

fn torus_mul(field: &FpField, left: u64, right: u64, work: &mut StageCost) -> u64 {
    work.torus_multiplications += 1;
    field.mul(left, right, work)
}

fn bounded_destination_dlog(
    field: &FpField,
    generator: u64,
    target: u64,
    order: u64,
    work: &mut StageCost,
) -> Result<u64, String> {
    let mut power = 1;
    for scalar in 0..order {
        work.equality_checks += 1;
        if power == target {
            let replay = field.pow(generator, scalar, work);
            work.equality_checks += 1;
            if replay != target {
                return Err("destination power replay failed".into());
            }
            return Ok(scalar);
        }
        power = torus_mul(field, power, generator, work);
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

fn point_order(
    curve: &FpCurve,
    point: &FpPoint,
    bound: usize,
    work: &mut StageCost,
) -> Result<u64, String> {
    let mut current = FpPoint::Infinity;
    for order in 1..=bound {
        current = curve.add(&current, point, work)?;
        work.equality_checks += 1;
        if current == FpPoint::Infinity {
            return Ok(order as u64);
        }
    }
    Err("point order exceeds the enumerated source group".into())
}

fn gcd(mut left: u64, mut right: u64) -> u64 {
    while right != 0 {
        (left, right) = (right, left % right);
    }
    left
}

fn non_torsion_control(work: &mut StageCost) -> Result<(Vec<u64>, u64), String> {
    let d = 2;
    let curve = GlobalCurve {
        a1: Quadratic::zero(d),
        a2: Quadratic::zero(d),
        a3: Quadratic::zero(d),
        a4: Quadratic::integer(d, 1),
        a6: Quadratic::integer(d, 1),
    };
    let point = GlobalPoint::integer(d, 0, 1);
    if !curve.on_curve(&point, work) {
        return Err("non-torsion control fixture is off its curve".into());
    }
    let mut orders = Vec::new();
    let mut common = 0;
    for prime in (3..=97u64).filter(|prime| is_prime(*prime)) {
        let Some(root) = split_roots(d, prime, work).first().copied() else {
            continue;
        };
        let residue = Residue::new(d, prime, root, work)?;
        let (delta, _) = curve.invariants(work);
        if residue.reduce(&delta, work)? == 0 {
            continue;
        }
        let finite = curve.reduce(&residue, work)?;
        let reduced = point.reduce(&residue, work)?;
        let points = finite.enumerate_points(work);
        let order = point_order(&finite, &reduced, points.len(), work)?;
        orders.push(order);
        common = if common == 0 {
            order
        } else {
            gcd(common, order)
        };
        if orders.len() >= 2 && common == 1 {
            return Ok((orders, common));
        }
    }
    Err("non-torsion control did not obtain coprime good-reduction orders".into())
}

fn build_controls(
    candidate: &Candidate,
    sections: &[Section],
    source_points: &[FpPoint],
    source_curve: &FpCurve,
    nodal: &NodalModel,
    model: &mut StageCost,
    transport: &mut StageCost,
) -> Result<ControlCertificate, String> {
    let outside = source_points
        .iter()
        .find(|point| {
            **point != FpPoint::Infinity
                && !sections.iter().any(|section| section.source == **point)
        })
        .copied();
    let wrong_target = match outside {
        Some(point) => point,
        None => (0..source_curve.field.p)
            .flat_map(|x| (0..source_curve.field.p).map(move |y| FpPoint::Affine { x, y }))
            .find(|point| !source_curve.on_curve(point, &mut StageCost::default()))
            .ok_or_else(|| "no wrong-section control point found".to_string())?,
    };
    let wrong_section_rejected = coordinate_transport(&wrong_target, sections, transport).is_err();
    let mut duplicate = sections.to_vec();
    duplicate.push(sections[1].clone());
    let duplicate_section_rejected =
        coordinate_transport(&sections[1].source, &duplicate, transport).is_err();
    let non_split_prime = (3..=97u64)
        .filter(|prime| is_prime(*prime))
        .find(|prime| {
            BigInt::from(candidate.d).mod_floor(&BigInt::from(*prime)) != BigInt::zero()
                && split_roots(candidate.d, *prime, transport).is_empty()
        })
        .ok_or_else(|| "no non-split control prime found".to_string())?;
    let non_split_rejected = split_roots(candidate.d, non_split_prime, transport).is_empty();
    let (non_torsion_reduction_orders, non_torsion_order_gcd) = non_torsion_control(model)?;

    let nonsplit_curve = FpCurve {
        field: FpField::new(5)?,
        a1: 0,
        a2: 2,
        a3: 0,
        a4: 0,
        a6: 0,
    };
    let nonsplit_node_rejected = NodalModel::new(nonsplit_curve, transport).is_err();
    let cuspidal_curve = FpCurve {
        field: FpField::new(5)?,
        a1: 0,
        a2: 0,
        a3: 0,
        a4: 0,
        a6: 0,
    };
    let cuspidal_node_rejected = NodalModel::new(cuspidal_curve, transport).is_err();
    let torus_values: BTreeSet<u64> = sections.iter().map(|section| section.torus).collect();
    let wrong_torus = (1..nodal.curve.field.p)
        .find(|value| !torus_values.contains(value))
        .ok_or_else(|| "no wrong-torus control value found".to_string())?;
    let wrong_torus_target_rejected = bounded_destination_dlog(
        &nodal.curve.field,
        sections[1].torus,
        wrong_torus,
        13,
        transport,
    )
    .is_err();
    let singular_node_rejected = nodal.torus_forward(&nodal.node, transport).is_err();
    let wrong_return =
        source_curve.scalar_mul(2, &sections[1].source, transport)? != sections[1].source;
    let controls = ControlCertificate {
        wrong_section_rejected,
        duplicate_section_rejected,
        non_split_prime,
        non_split_rejected,
        non_torsion_curve: "E/Q(sqrt(2)): y^2=x^3+x+1, P=(0,1)".into(),
        non_torsion_reduction_orders,
        non_torsion_order_gcd,
        nonsplit_node_rejected,
        cuspidal_node_rejected,
        wrong_torus_target_rejected,
        singular_node_rejected,
        wrong_return_rejected: wrong_return,
    };
    model.certificate_checks += 1;
    if !wrong_section_rejected
        || !duplicate_section_rejected
        || !non_split_rejected
        || non_torsion_order_gcd != 1
        || !nonsplit_node_rejected
        || !cuspidal_node_rejected
        || !wrong_torus_target_rejected
        || !singular_node_rejected
        || !wrong_return
    {
        return Err("a required negative control was accepted".into());
    }
    Ok(controls)
}

fn build_positive(
    selection: Selection,
    summary: SearchSummary,
) -> Result<FrozenCertificate, String> {
    let Selection {
        candidate,
        source,
        auxiliary,
    } = selection;
    let mut model = summary.cost.clone();
    let multiples = global_multiples(&candidate, &mut model)?;
    let source_residue = Residue::new(candidate.d, source.prime, source.root, &mut model)?;
    let auxiliary_residue = Residue::new(candidate.d, auxiliary.prime, auxiliary.root, &mut model)?;
    model.equality_checks += 2;
    if source_residue.reduce(&candidate.discriminant, &mut model)? == 0
        || auxiliary_residue.reduce(&candidate.discriminant, &mut model)? != 0
    {
        return Err("selected good-source/bad-auxiliary hypotheses changed".into());
    }
    if auxiliary_residue.reduce(&candidate.c4, &mut model)? == 0 {
        return Err("selected auxiliary c4 is not a unit".into());
    }
    let lifted = Residue::new(
        candidate.d,
        auxiliary.prime * auxiliary.prime,
        hensel_root(candidate.d, auxiliary.prime, auxiliary.root, &mut model)?,
        &mut model,
    )?;
    if lifted.reduce(&candidate.discriminant, &mut model)? == 0 {
        return Err("selected auxiliary discriminant valuation is not one".into());
    }
    let source_curve = candidate.curve.reduce(&source_residue, &mut model)?;
    let source_points = source_curve.enumerate_points(&mut model);
    let trace = source.prime as i64 + 1 - source_points.len() as i64;
    if trace != source.trace
        || source_points.len() != source.group_order
        || trace.rem_euclid(source.prime as i64) == 0
    {
        return Err("selected source ordinary certificate changed".into());
    }
    let nodal = NodalModel::new(
        candidate.curve.reduce(&auxiliary_residue, &mut model)?,
        &mut model,
    )?;
    let mut sections = Vec::new();
    for global in &multiples {
        let source_point = global.reduce(&source_residue, &mut model)?;
        let special = global.reduce(&auxiliary_residue, &mut model)?;
        let torus = nodal.torus_forward(&special, &mut model)?;
        sections.push(Section {
            global: global.clone(),
            source: source_point,
            special,
            torus,
        });
    }
    if sections
        .iter()
        .map(|section| section.source)
        .collect::<BTreeSet<_>>()
        .len()
        != 13
        || sections
            .iter()
            .map(|section| section.torus)
            .collect::<BTreeSet<_>>()
            .len()
            != 13
    {
        return Err("selected section reductions are not injective".into());
    }
    model.equality_checks += 3;
    if candidate.curve.neg(&sections[1].global, &mut model) != sections[12].global
        || source_curve.neg(&sections[1].source, &mut model) != sections[12].source
        || nodal.curve.neg(&sections[1].special, &mut model) != sections[12].special
    {
        return Err("global/source/special negation certificate failed".into());
    }
    let mut reduction_homomorphism_pairs = 0;
    for left in 0..13 {
        for right in 0..13 {
            let expected =
                candidate
                    .curve
                    .add(&sections[left].global, &sections[right].global, &mut model)?;
            let expected_source = expected.reduce(&source_residue, &mut model)?;
            let expected_special = expected.reduce(&auxiliary_residue, &mut model)?;
            model.equality_checks += 2;
            if expected_source
                != source_curve.add(&sections[left].source, &sections[right].source, &mut model)?
                || expected_special
                    != nodal.curve.add(
                        &sections[left].special,
                        &sections[right].special,
                        &mut model,
                    )?
            {
                return Err("global/residue reduction is not homomorphic".into());
            }
            reduction_homomorphism_pairs += 1;
        }
    }
    let torus_generator = sections[1].torus;
    model.equality_checks += 2;
    if torus_generator != auxiliary.torus_generator
        || torus_generator == 1
        || auxiliary_residue
            .field()
            .pow(torus_generator, 13, &mut model)
            != 1
        || (auxiliary.prime - 1) % 13 != 0
    {
        return Err("selected destination generator does not have exact order 13".into());
    }

    let mut transport = StageCost::default();
    let mut homomorphism_pairs = 0;
    for left in &sections {
        for right in &sections {
            let sum = nodal.add_smooth(&left.special, &right.special, &mut transport)?;
            let forward = nodal.torus_forward(&sum, &mut transport)?;
            let product = torus_mul(&nodal.curve.field, left.torus, right.torus, &mut transport);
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
            return Err("inverse torus point differs from the section reduction".into());
        }
        inverse_round_trips += 1;
    }
    let controls = build_controls(
        &candidate,
        &sections,
        &source_points,
        &source_curve,
        &nodal,
        &mut model,
        &mut transport,
    )?;

    let mut targets = Vec::new();
    let mut destination = StageCost::default();
    let mut return_map = StageCost::default();
    for evaluator_scalar in 1..13u64 {
        let target = sections[evaluator_scalar as usize].source;
        let mut target_transport = StageCost::default();
        let torus_target = coordinate_transport(&target, &sections, &mut target_transport)?;
        let mut target_destination = StageCost::default();
        let recovered_scalar = bounded_destination_dlog(
            &nodal.curve.field,
            torus_generator,
            torus_target,
            13,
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
    let mut cold_total = model.clone();
    cold_total.add_assign(&transport);
    cold_total.add_assign(&destination);
    cold_total.add_assign(&return_map);
    let sections_json = sections
        .iter()
        .enumerate()
        .map(|(index, section)| SectionCertificate {
            scalar: index as u64,
            global_point: section.global.display(),
            source_point: section.source.to_string(),
            special_point: section.special.to_string(),
            torus_image: section.torus,
        })
        .collect();
    let positive = PositiveCertificate {
        parameter: candidate.name(),
        field: format!("Q(sqrt({}))", candidate.d),
        global_curve: format!(
            "y^2+({})*xy+({})*y=x^3+({})*x^2",
            candidate.curve.a1.display(),
            candidate.curve.a3.display(),
            candidate.curve.a2.display()
        ),
        global_generator: multiples[1].display(),
        global_s: candidate.s.display(),
        global_discriminant: candidate.discriminant.display(),
        global_c4: candidate.c4.display(),
        source,
        auxiliary,
        source_ordinary: true,
        global_generator_order: 13,
        torus_generator_order: 13,
        homomorphism_pairs,
        reduction_homomorphism_pairs,
        inverse_round_trips,
        sections: sections_json,
        targets,
        controls,
        model_construction: model,
        transport,
        destination,
        return_map,
        cold_total,
    };
    Ok(FrozenCertificate {
        schema: "nf-neron-certificate/v1".into(),
        protocol: "EXP-NF-NERON-20261225-V1".into(),
        decision: "map-certified".into(),
        destination_dlp_disclosure:
            "ordinary bounded exhaustive finite-field DLP with power replay; fully charged".into(),
        performance_claim: false,
        search: summary,
        positive: Some(positive),
        bounded_scope_obstruction: None,
    })
}

pub fn run_frozen_certificate() -> Result<FrozenCertificate, String> {
    let search = search_frozen_family()?;
    match search.selected {
        Some(selection) => build_positive(selection, search.summary),
        None => Ok(FrozenCertificate {
            schema: "nf-neron-certificate/v1".into(),
            protocol: "EXP-NF-NERON-20261225-V1".into(),
            decision: "bounded-obstruction".into(),
            destination_dlp_disclosure: "no destination was reached; the frozen protocol charges ordinary finite-field DLP for any positive map".into(),
            performance_claim: false,
            search: search.summary,
            positive: None,
            bounded_scope_obstruction: Some(
                "No reduced t=m/n with |m|,n<=4 has a frozen split good-ordinary source and distinct split I_1 auxiliary prime with an order-13 smooth section and torus image. This is exhaustive only for the declared bounds.".into(),
            ),
        }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quadratic_arithmetic_and_residue_maps_are_exact() {
        let d = 17;
        let sqrt_d = Quadratic::new(d, BigRational::zero(), BigRational::one());
        let mut work = StageCost::default();
        assert_eq!(sqrt_d.mul(&sqrt_d, &mut work), Quadratic::integer(d, 17));
        let value = Quadratic::integer(d, 3).add(&sqrt_d.scale(rational(2), &mut work));
        assert_eq!(
            value.mul(&value.inv(&mut work).unwrap(), &mut work),
            Quadratic::integer(d, 1)
        );
        let residue = Residue::new(d, 13, 2, &mut work).unwrap();
        assert_eq!(residue.reduce(&sqrt_d, &mut work).unwrap(), 2);
        assert_eq!(split_roots(d, 3, &mut work), Vec::<u64>::new());
        assert_eq!(split_roots(d, 13, &mut work), vec![2, 11]);
        let lifted = hensel_root(d, 13, 2, &mut work).unwrap();
        assert_eq!((lifted * lifted) % 169, 17);
    }

    #[test]
    fn literature_t2_model_has_certified_order_13() {
        let mut work = StageCost::default();
        let candidate = Candidate::new(2, 1, &mut work).unwrap();
        assert_eq!(candidate.d, 17);
        assert_eq!(candidate.s.b, rational(1));
        let multiples = global_multiples(&candidate, &mut work).unwrap();
        assert_eq!(multiples.len(), 13);
        assert_eq!(multiples[0], GlobalPoint::Infinity);
        assert_eq!(
            candidate
                .curve
                .scalar_mul(13, &multiples[1], &mut work)
                .unwrap(),
            GlobalPoint::Infinity
        );
        assert!(multiples[1..13]
            .iter()
            .all(|point| point != &GlobalPoint::Infinity));
        assert!(multiples
            .iter()
            .all(|point| candidate.curve.on_curve(point, &mut work)));
        assert_eq!(
            candidate.curve.a3,
            candidate.curve.a2.scale(rational(32), &mut work)
        );
    }

    #[test]
    fn non_torsion_control_has_coprime_good_reduction_orders() {
        let mut work = StageCost::default();
        let (orders, common) = non_torsion_control(&mut work).unwrap();
        assert!(orders.len() >= 2);
        assert_eq!(common, 1);
    }

    #[test]
    fn frozen_search_and_all_certificates_replay() {
        let first = run_frozen_certificate().unwrap();
        let second = run_frozen_certificate().unwrap();
        assert_eq!(
            serde_json::to_vec(&first).unwrap(),
            serde_json::to_vec(&second).unwrap()
        );
        if first.decision == "bounded-obstruction" {
            assert_eq!(
                first.search.reduced_parameters_enumerated,
                first.search.rows.len()
            );
        } else {
            assert!(first.search.rows.len() <= first.search.reduced_parameters_enumerated);
        }
        match first.decision.as_str() {
            "map-certified" => {
                let positive = first.positive.as_ref().unwrap();
                assert_eq!(positive.global_generator_order, 13);
                assert_eq!(positive.parameter, "t=-4/1,D=6641");
                assert_eq!(positive.source.prime, 31);
                assert_eq!(positive.source.root, 10);
                assert_eq!(positive.source.group_order, 26);
                assert_eq!(positive.source.trace, 6);
                assert_eq!(positive.auxiliary.prime, 131);
                assert_eq!(positive.auxiliary.root, 22);
                assert_eq!(positive.auxiliary.node, "(106,32)");
                assert_eq!(positive.auxiliary.tangent_slopes, [10, 47]);
                assert_eq!(positive.auxiliary.torus_generator, 113);
                assert_eq!(
                    positive
                        .sections
                        .iter()
                        .map(|section| section.torus_image)
                        .collect::<Vec<_>>(),
                    [1, 113, 62, 63, 45, 107, 39, 84, 60, 99, 52, 112, 80]
                );
                assert!(positive.source_ordinary);
                assert_eq!(positive.reduction_homomorphism_pairs, 169);
                assert_eq!(positive.homomorphism_pairs, 169);
                assert_eq!(positive.inverse_round_trips, 13);
                assert_eq!(positive.targets.len(), 12);
                assert!(positive.targets.iter().all(|target| target.source_replay));
                assert_eq!(
                    positive
                        .targets
                        .iter()
                        .map(|target| target.recovered_scalar)
                        .collect::<Vec<_>>(),
                    (1..13).collect::<Vec<_>>()
                );
                assert_eq!(positive.controls.non_torsion_order_gcd, 1);
                let mut cold = positive.model_construction.clone();
                cold.add_assign(&positive.transport);
                cold.add_assign(&positive.destination);
                cold.add_assign(&positive.return_map);
                assert_eq!(cold, positive.cold_total);
            }
            "bounded-obstruction" => {
                assert!(first.positive.is_none());
                assert!(first
                    .search
                    .rows
                    .iter()
                    .all(|row| row.compatible_pairs == 0));
                assert!(first.bounded_scope_obstruction.is_some());
            }
            other => panic!("unexpected decision {other}"),
        }
    }
}
