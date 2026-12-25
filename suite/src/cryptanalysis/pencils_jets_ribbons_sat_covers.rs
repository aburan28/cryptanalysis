//! Exact counted arithmetic for elliptic quotients of the bielliptic quartic
//! `C: v^4 = x^3 + a*x + b`, its deck involution, and explicit line relations.
//!
//! The map is `pi(x,v) = (x,v^2)` on `E: y^2 = x^3+a*x+b`, with
//! `pi((1:0:0)) = O`.  This module deliberately proves only what its witnesses
//! say: line sections certify principal divisors, and the Prym routine checks
//! the *exact* anti-invariant kernel `D + sigma(D) = 0`.  It does not enumerate
//! Jacobian or Prym rational points and it is not a SAT solver.
//!
//! Generalized-Jacobian checks support a reduced modulus consisting of rational
//! ramification points.  A line function is normalized to be `1` at every point
//! of that modulus.  Higher-order moduli, non-line principal certificates and
//! jets at the quartic point at infinity are unsupported.

use std::cell::Cell;
use std::collections::BTreeMap;
use std::fmt;

/// Deterministic operation counts.  Addition and subtraction are both `adds`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FieldOps {
    pub adds: u64,
    pub muls: u64,
    pub inversions: u64,
    pub legendre_tests: u64,
    pub square_roots: u64,
}

/// A prime field with interior, deterministic operation accounting.
#[derive(Clone, Debug)]
pub struct PrimeField {
    p: u64,
    ops: Cell<FieldOps>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    InvalidModulus,
    NoncanonicalElement,
    DivisionByZero,
    Nonsquare,
    SingularCurve,
    InvalidPoint,
    InvalidLine,
    InvalidSection,
    InvalidDivisor,
    NonPrincipalRelation,
    NotGeneralizedPrincipal,
    NotAntiInvariant,
    UnsupportedInfinityJet,
    UnsupportedConstruction,
    ArithmeticOverflow,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for Error {}

fn prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n % 2 == 0 {
        return n == 2;
    }
    let mut d = 3u64;
    while d <= n / d {
        if n % d == 0 {
            return false;
        }
        d += 2;
    }
    true
}

impl PrimeField {
    pub fn new(p: u64) -> Result<Self, Error> {
        if p <= 3 || !prime(p) {
            return Err(Error::InvalidModulus);
        }
        Ok(Self {
            p,
            ops: Cell::new(FieldOps::default()),
        })
    }

    pub fn modulus(&self) -> u64 {
        self.p
    }

    pub fn ops(&self) -> FieldOps {
        self.ops.get()
    }

    pub fn reset_ops(&self) {
        self.ops.set(FieldOps::default());
    }

    fn charge(&self, f: impl FnOnce(&mut FieldOps)) {
        let mut ops = self.ops.get();
        f(&mut ops);
        self.ops.set(ops);
    }

    pub fn canonical(&self, x: u64) -> Result<u64, Error> {
        if x < self.p {
            Ok(x)
        } else {
            Err(Error::NoncanonicalElement)
        }
    }

    pub fn add(&self, a: u64, b: u64) -> u64 {
        self.charge(|ops| ops.adds += 1);
        ((a as u128 + b as u128) % self.p as u128) as u64
    }

    pub fn sub(&self, a: u64, b: u64) -> u64 {
        self.charge(|ops| ops.adds += 1);
        ((a as u128 + self.p as u128 - (b % self.p) as u128) % self.p as u128) as u64
    }

    pub fn neg(&self, a: u64) -> u64 {
        self.sub(0, a)
    }

    pub fn mul(&self, a: u64, b: u64) -> u64 {
        self.charge(|ops| ops.muls += 1);
        (a as u128 * b as u128 % self.p as u128) as u64
    }

    pub fn square(&self, a: u64) -> u64 {
        self.mul(a, a)
    }

    pub fn pow(&self, mut a: u64, mut exponent: u64) -> u64 {
        let mut out = 1;
        while exponent != 0 {
            if exponent & 1 != 0 {
                out = self.mul(out, a);
            }
            exponent >>= 1;
            if exponent != 0 {
                a = self.square(a);
            }
        }
        out
    }

    pub fn inverse(&self, a: u64) -> Result<u64, Error> {
        self.canonical(a)?;
        if a == 0 {
            return Err(Error::DivisionByZero);
        }
        self.charge(|ops| ops.inversions += 1);
        Ok(self.pow(a, self.p - 2))
    }

    pub fn legendre(&self, a: u64) -> Result<i8, Error> {
        self.canonical(a)?;
        self.charge(|ops| ops.legendre_tests += 1);
        if a == 0 {
            return Ok(0);
        }
        Ok(if self.pow(a, (self.p - 1) / 2) == 1 {
            1
        } else {
            -1
        })
    }

    /// Tonelli-Shanks, including the `p = 3 mod 4` fast path.
    pub fn sqrt(&self, a: u64) -> Result<u64, Error> {
        self.canonical(a)?;
        self.charge(|ops| ops.square_roots += 1);
        if a == 0 {
            return Ok(0);
        }
        if self.legendre(a)? != 1 {
            return Err(Error::Nonsquare);
        }
        if self.p % 4 == 3 {
            return Ok(self.pow(a, (self.p + 1) / 4));
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q % 2 == 0 {
            q /= 2;
            s += 1;
        }
        // A deterministic nonresidue search.  Legendre calls remain charged.
        let mut z = 2;
        while self.legendre(z)? != -1 {
            z += 1;
        }
        let mut c = self.pow(z, q);
        let mut x = self.pow(a, (q + 1) / 2);
        let mut t = self.pow(a, q);
        let mut m = s;
        while t != 1 {
            let mut i = 1u32;
            let mut t2i = self.square(t);
            while t2i != 1 {
                t2i = self.square(t2i);
                i += 1;
                if i >= m {
                    return Err(Error::Nonsquare);
                }
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            x = self.mul(x, b);
            t = self.mul(t, self.square(b));
            c = self.square(b);
            m = i;
        }
        Ok(x)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum EllipticPoint {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum QuarticPoint {
    Infinity,
    Affine { x: u64, v: u64 },
}

#[derive(Clone, Debug)]
pub struct EllipticCurve {
    field: PrimeField,
    pub a: u64,
    pub b: u64,
}

impl EllipticCurve {
    pub fn new(p: u64, a: u64, b: u64) -> Result<Self, Error> {
        let field = PrimeField::new(p)?;
        field.canonical(a)?;
        field.canonical(b)?;
        let discriminant = field.add(
            field.mul(4, field.pow(a, 3)),
            field.mul(27, field.square(b)),
        );
        if discriminant == 0 {
            return Err(Error::SingularCurve);
        }
        Ok(Self { field, a, b })
    }

    pub fn field(&self) -> &PrimeField {
        &self.field
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let f = &self.field;
        f.add(f.add(f.pow(x, 3), f.mul(self.a, x)), self.b)
    }

    pub fn contains(&self, point: EllipticPoint) -> bool {
        match point {
            EllipticPoint::Infinity => true,
            EllipticPoint::Affine { x, y } => {
                x < self.field.p && y < self.field.p && self.field.square(y) == self.rhs(x)
            }
        }
    }

    pub fn negate(&self, point: EllipticPoint) -> Result<EllipticPoint, Error> {
        if !self.contains(point) {
            return Err(Error::InvalidPoint);
        }
        Ok(match point {
            EllipticPoint::Infinity => EllipticPoint::Infinity,
            EllipticPoint::Affine { x, y } => EllipticPoint::Affine {
                x,
                y: self.field.neg(y),
            },
        })
    }

    fn add_valid(&self, left: EllipticPoint, right: EllipticPoint) -> Result<EllipticPoint, Error> {
        let f = &self.field;
        let (x, y, u, v) = match (left, right) {
            (EllipticPoint::Infinity, _) => return Ok(right),
            (_, EllipticPoint::Infinity) => return Ok(left),
            (EllipticPoint::Affine { x, y }, EllipticPoint::Affine { x: u, y: v }) => (x, y, u, v),
        };
        if x == u && f.add(y, v) == 0 {
            return Ok(EllipticPoint::Infinity);
        }
        let slope = if left == right {
            f.mul(
                f.add(f.mul(3, f.square(x)), self.a),
                f.inverse(f.mul(2, y))?,
            )
        } else {
            f.mul(f.sub(v, y), f.inverse(f.sub(u, x))?)
        };
        let nx = f.sub(f.sub(f.square(slope), x), u);
        Ok(EllipticPoint::Affine {
            x: nx,
            y: f.sub(f.mul(slope, f.sub(x, nx)), y),
        })
    }

    pub fn add(&self, left: EllipticPoint, right: EllipticPoint) -> Result<EllipticPoint, Error> {
        if !self.contains(left) || !self.contains(right) {
            return Err(Error::InvalidPoint);
        }
        self.add_valid(left, right)
    }

    pub fn scalar_mul(
        &self,
        mut point: EllipticPoint,
        mut scalar: u64,
    ) -> Result<EllipticPoint, Error> {
        if !self.contains(point) {
            return Err(Error::InvalidPoint);
        }
        let mut out = EllipticPoint::Infinity;
        while scalar != 0 {
            if scalar & 1 != 0 {
                out = self.add_valid(out, point)?;
            }
            point = self.add_valid(point, point)?;
            scalar >>= 1;
        }
        Ok(out)
    }
}

/// A signed divisor.  Construction through the curve/cover methods validates points.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Divisor<P> {
    pub terms: Vec<(P, i64)>,
}

impl<P: Copy + Ord> Divisor<P> {
    pub fn normalized(&self) -> Result<Self, Error> {
        let mut map = BTreeMap::new();
        for &(point, coefficient) in &self.terms {
            let entry = map.entry(point).or_insert(0i64);
            *entry = entry
                .checked_add(coefficient)
                .ok_or(Error::ArithmeticOverflow)?;
        }
        Ok(Self {
            terms: map.into_iter().filter(|(_, n)| *n != 0).collect(),
        })
    }

    pub fn degree(&self) -> Result<i64, Error> {
        self.terms.iter().try_fold(0i64, |sum, (_, n)| {
            sum.checked_add(*n).ok_or(Error::ArithmeticOverflow)
        })
    }

    pub fn is_zero(&self) -> Result<bool, Error> {
        Ok(self.normalized()?.terms.is_empty())
    }

    pub fn negated(&self) -> Result<Self, Error> {
        Ok(Self {
            terms: self
                .terms
                .iter()
                .map(|&(p, n)| {
                    n.checked_neg()
                        .map(|n| (p, n))
                        .ok_or(Error::ArithmeticOverflow)
                })
                .collect::<Result<Vec<_>, Error>>()?,
        })
    }

    pub fn added(&self, other: &Self) -> Result<Self, Error> {
        let mut terms = self.terms.clone();
        terms.extend_from_slice(&other.terms);
        Self { terms }.normalized()
    }
}

/// `a*x + b*y + c = 0`, normalized projectively.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EllipticLine {
    pub a: u64,
    pub b: u64,
    pub c: u64,
}

/// `a*x + b*v + c = 0`, normalized projectively.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct QuarticLine {
    pub a: u64,
    pub b: u64,
    pub c: u64,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LineSection<P, L> {
    pub line: L,
    pub terms: Vec<(P, u8)>,
}

fn trim(poly: &mut Vec<u64>) {
    while poly.last() == Some(&0) {
        poly.pop();
    }
}

fn make_monic(field: &PrimeField, poly: &mut [u64]) -> Result<(), Error> {
    let leading = poly.last().copied().ok_or(Error::InvalidSection)?;
    let inverse = field.inverse(leading)?;
    for coefficient in poly {
        *coefficient = field.mul(*coefficient, inverse);
    }
    Ok(())
}

fn divide_root(field: &PrimeField, poly: &[u64], root: u64) -> Result<Vec<u64>, Error> {
    if poly.len() < 2 {
        return Err(Error::InvalidSection);
    }
    let mut quotient = vec![0; poly.len() - 1];
    let last = quotient.len() - 1;
    quotient[last] = poly[last + 1];
    for i in (0..last).rev() {
        quotient[i] = field.add(poly[i + 1], field.mul(root, quotient[i + 1]));
    }
    if field.add(poly[0], field.mul(root, quotient[0])) != 0 {
        return Err(Error::InvalidSection);
    }
    trim(&mut quotient);
    Ok(quotient)
}

fn normalize_line(field: &PrimeField, a: u64, b: u64, c: u64) -> Result<(u64, u64, u64), Error> {
    field.canonical(a)?;
    field.canonical(b)?;
    field.canonical(c)?;
    let pivot = [a, b, c]
        .into_iter()
        .find(|&x| x != 0)
        .ok_or(Error::InvalidLine)?;
    let inverse = field.inverse(pivot)?;
    Ok((
        field.mul(a, inverse),
        field.mul(b, inverse),
        field.mul(c, inverse),
    ))
}

impl EllipticCurve {
    pub fn line(&self, a: u64, b: u64, c: u64) -> Result<EllipticLine, Error> {
        let (a, b, c) = normalize_line(&self.field, a, b, c)?;
        Ok(EllipticLine { a, b, c })
    }

    /// Enumerate the roots of the line-substitution polynomial, retaining multiplicity.
    pub fn line_section(
        &self,
        line: EllipticLine,
    ) -> Result<LineSection<EllipticPoint, EllipticLine>, Error> {
        let f = &self.field;
        let EllipticLine { a, b, c } = self.line(line.a, line.b, line.c)?;
        let mut terms = Vec::new();
        if b == 0 {
            let x = f.mul(f.neg(c), f.inverse(a)?);
            let rhs = self.rhs(x);
            if rhs == 0 {
                terms.push((EllipticPoint::Affine { x, y: 0 }, 2));
            } else if let Ok(y) = f.sqrt(rhs) {
                let other = f.neg(y);
                terms.push((EllipticPoint::Affine { x, y }, 1));
                terms.push((EllipticPoint::Affine { x, y: other }, 1));
            } else {
                return Err(Error::InvalidSection);
            }
            terms.push((EllipticPoint::Infinity, 1));
        } else {
            let slope = f.mul(f.neg(a), f.inverse(b)?);
            let intercept = f.mul(f.neg(c), f.inverse(b)?);
            // (m*x+n)^2 - x^3-a*x-b, low-degree first.
            let mut polynomial = vec![
                f.sub(f.square(intercept), self.b),
                f.sub(f.mul(f.mul(2, slope), intercept), self.a),
                f.sub(f.square(slope), 0),
                f.neg(1),
            ];
            trim(&mut polynomial);
            for x in 0..f.p {
                if polynomial.is_empty() {
                    break;
                }
                let y = f.add(f.mul(slope, x), intercept);
                let mut multiplicity = 0u8;
                while polynomial.len() > 1 && divide_root(f, &polynomial, x).is_ok() {
                    polynomial = divide_root(f, &polynomial, x)?;
                    multiplicity += 1;
                }
                if multiplicity != 0 {
                    terms.push((EllipticPoint::Affine { x, y }, multiplicity));
                }
            }
        }
        let section = LineSection { line, terms };
        self.verify_line_section(&section)?;
        Ok(section)
    }

    pub fn verify_line_section(
        &self,
        section: &LineSection<EllipticPoint, EllipticLine>,
    ) -> Result<(), Error> {
        let f = &self.field;
        let line = self.line(section.line.a, section.line.b, section.line.c)?;
        if line != section.line {
            return Err(Error::InvalidSection);
        }
        let mut polynomial;
        let mut expected_infinity = 0u8;
        if line.b == 0 {
            if line.a == 0 {
                return Err(Error::InvalidSection);
            }
            let x = f.mul(f.neg(line.c), f.inverse(line.a)?);
            // Y^2-rhs(x), with x held fixed.
            polynomial = vec![f.neg(self.rhs(x)), 0, 1];
            expected_infinity = 1;
        } else {
            let slope = f.mul(f.neg(line.a), f.inverse(line.b)?);
            let intercept = f.mul(f.neg(line.c), f.inverse(line.b)?);
            polynomial = vec![
                f.sub(f.square(intercept), self.b),
                f.sub(f.mul(f.mul(2, slope), intercept), self.a),
                f.square(slope),
                f.neg(1),
            ];
        }
        trim(&mut polynomial);
        make_monic(f, &mut polynomial)?;
        let mut infinity = 0u8;
        let mut total = 0u32;
        let mut seen = BTreeMap::<EllipticPoint, u8>::new();
        for &(point, multiplicity) in &section.terms {
            if multiplicity == 0
                || !self.contains(point)
                || seen.insert(point, multiplicity).is_some()
            {
                return Err(Error::InvalidSection);
            }
            total = total
                .checked_add(multiplicity as u32)
                .ok_or(Error::ArithmeticOverflow)?;
            match point {
                EllipticPoint::Infinity => {
                    infinity = infinity
                        .checked_add(multiplicity)
                        .ok_or(Error::ArithmeticOverflow)?
                }
                EllipticPoint::Affine { x, y } => {
                    if f.add(f.add(f.mul(line.a, x), f.mul(line.b, y)), line.c) != 0 {
                        return Err(Error::InvalidSection);
                    }
                    let root = if line.b == 0 { y } else { x };
                    for _ in 0..multiplicity {
                        polynomial = divide_root(f, &polynomial, root)?;
                    }
                }
            }
        }
        if infinity != expected_infinity
            || total != 3
            || polynomial.len() > 1
            || polynomial.first().copied().unwrap_or(0) != 1
        {
            return Err(Error::InvalidSection);
        }
        Ok(())
    }

    pub fn validate_divisor(
        &self,
        divisor: &Divisor<EllipticPoint>,
    ) -> Result<Divisor<EllipticPoint>, Error> {
        if divisor.terms.iter().any(|&(p, _)| !self.contains(p)) {
            return Err(Error::InvalidDivisor);
        }
        divisor.normalized()
    }

    /// Verify an arbitrary coordinate-only target relation.  No scalar or DLP
    /// oracle is accepted: signed input terms plus `target_coefficient*Q` must
    /// be exactly the sum of the supplied principal line divisors.
    pub fn verify_arbitrary_target_relation(
        &self,
        target: EllipticPoint,
        target_coefficient: i64,
        terms: &[(EllipticPoint, i64)],
        sections: &[LineSection<EllipticPoint, EllipticLine>],
    ) -> Result<(), Error> {
        if !self.contains(target) {
            return Err(Error::InvalidPoint);
        }
        let mut all = terms.to_vec();
        all.push((target, target_coefficient));
        let left = self.validate_divisor(&Divisor { terms: all })?;
        let mut right = Divisor { terms: Vec::new() };
        for section in sections {
            self.verify_line_section(section)?;
            let mut section_terms = section
                .terms
                .iter()
                .map(|&(p, n)| (p, -(n as i64)))
                .collect::<Vec<_>>();
            // div(line) = section - 3*O on a plane cubic.
            section_terms.push((EllipticPoint::Infinity, 3));
            right = right.added(&Divisor {
                terms: section_terms,
            })?;
        }
        if left.added(&right)?.is_zero()? {
            Ok(())
        } else {
            Err(Error::NonPrincipalRelation)
        }
    }
}

/// The genus-three quartic and its explicit degree-two elliptic quotient.
#[derive(Clone, Debug)]
pub struct BiellipticQuarticCover {
    elliptic: EllipticCurve,
}

impl BiellipticQuarticCover {
    pub fn new(p: u64, a: u64, b: u64) -> Result<Self, Error> {
        Ok(Self {
            elliptic: EllipticCurve::new(p, a, b)?,
        })
    }

    pub fn elliptic(&self) -> &EllipticCurve {
        &self.elliptic
    }

    pub fn field(&self) -> &PrimeField {
        self.elliptic.field()
    }

    pub fn contains(&self, point: QuarticPoint) -> bool {
        match point {
            QuarticPoint::Infinity => true,
            QuarticPoint::Affine { x, v } => {
                x < self.field().p
                    && v < self.field().p
                    && self.field().pow(v, 4) == self.elliptic.rhs(x)
            }
        }
    }

    pub fn map(&self, point: QuarticPoint) -> Result<EllipticPoint, Error> {
        if !self.contains(point) {
            return Err(Error::InvalidPoint);
        }
        Ok(match point {
            QuarticPoint::Infinity => EllipticPoint::Infinity,
            QuarticPoint::Affine { x, v } => EllipticPoint::Affine {
                x,
                y: self.field().square(v),
            },
        })
    }

    pub fn deck(&self, point: QuarticPoint) -> Result<QuarticPoint, Error> {
        if !self.contains(point) {
            return Err(Error::InvalidPoint);
        }
        Ok(match point {
            QuarticPoint::Infinity => QuarticPoint::Infinity,
            QuarticPoint::Affine { x, v } => QuarticPoint::Affine {
                x,
                v: self.field().neg(v),
            },
        })
    }

    /// The two points of a nonramified geometric fiber coincide at ramification.
    pub fn fiber(&self, point: QuarticPoint) -> Result<[QuarticPoint; 2], Error> {
        Ok([point, self.deck(point)?])
    }

    pub fn map_has_degree_two_kernel(&self, point: QuarticPoint) -> Result<bool, Error> {
        let fiber = self.fiber(point)?;
        Ok(self.map(fiber[0])? == self.map(fiber[1])?
            && self.map(self.deck(fiber[0])?)? == self.map(point)?)
    }

    pub fn ramification_points(&self) -> Vec<QuarticPoint> {
        let mut points = vec![QuarticPoint::Infinity];
        // This explicit scan is intended for small fields.  It avoids an
        // uncounted generic polynomial factorization backend.
        for x in 0..self.field().p {
            if self.elliptic.rhs(x) == 0 {
                points.push(QuarticPoint::Affine { x, v: 0 });
            }
        }
        points
    }

    pub fn check_ramification(&self, point: QuarticPoint) -> Result<bool, Error> {
        if !self.contains(point) {
            return Err(Error::InvalidPoint);
        }
        Ok(self.deck(point)? == point)
    }

    pub fn validate_divisor(
        &self,
        divisor: &Divisor<QuarticPoint>,
    ) -> Result<Divisor<QuarticPoint>, Error> {
        if divisor.terms.iter().any(|&(p, _)| !self.contains(p)) {
            return Err(Error::InvalidDivisor);
        }
        divisor.normalized()
    }

    /// Additive elliptic pushforward `pi_*`, with no quotient by principal divisors.
    pub fn pushforward(
        &self,
        divisor: &Divisor<QuarticPoint>,
    ) -> Result<Divisor<EllipticPoint>, Error> {
        let divisor = self.validate_divisor(divisor)?;
        let mut terms = Vec::with_capacity(divisor.terms.len());
        for &(point, coefficient) in &divisor.terms {
            terms.push((self.map(point)?, coefficient));
        }
        Divisor { terms }.normalized()
    }

    /// Deck-conjugate sum, also the norm pullback/pushforward on divisors.
    pub fn norm(&self, divisor: &Divisor<QuarticPoint>) -> Result<Divisor<QuarticPoint>, Error> {
        let divisor = self.validate_divisor(divisor)?;
        let conjugate = Divisor {
            terms: divisor
                .terms
                .iter()
                .map(|&(p, n)| Ok((self.deck(p)?, n)))
                .collect::<Result<Vec<_>, Error>>()?,
        };
        divisor.added(&conjugate)
    }

    pub fn deck_kernel(&self, divisor: &Divisor<QuarticPoint>) -> Result<bool, Error> {
        let divisor = self.validate_divisor(divisor)?;
        let conjugate = Divisor {
            terms: divisor
                .terms
                .iter()
                .map(|&(p, n)| Ok((self.deck(p)?, -n)))
                .collect::<Result<Vec<_>, Error>>()?,
        };
        let anti = divisor.added(&conjugate)?;
        Ok(self.pushforward(&anti)?.is_zero()? && self.norm(&anti)?.is_zero()?)
    }

    pub fn line(&self, a: u64, b: u64, c: u64) -> Result<QuarticLine, Error> {
        let (a, b, c) = normalize_line(self.field(), a, b, c)?;
        Ok(QuarticLine { a, b, c })
    }

    pub fn line_section(
        &self,
        line: QuarticLine,
    ) -> Result<LineSection<QuarticPoint, QuarticLine>, Error> {
        let f = self.field();
        let line = self.line(line.a, line.b, line.c)?;
        let mut terms = Vec::new();
        if line.a == 0 {
            terms.push((QuarticPoint::Infinity, 1));
        }
        if line.b == 0 {
            let x = f.mul(f.neg(line.c), f.inverse(line.a)?);
            let rhs = self.elliptic.rhs(x);
            for v in 0..f.p {
                if f.pow(v, 4) == rhs {
                    // Multiplicity is recovered by verification below; determine it
                    // from the univariate polynomial to handle v=0 tangencies.
                    let mut polynomial = vec![f.neg(rhs), 0, 0, 0, 1];
                    let mut multiplicity = 0;
                    while divide_root(f, &polynomial, v).is_ok() {
                        polynomial = divide_root(f, &polynomial, v)?;
                        multiplicity += 1;
                    }
                    terms.push((QuarticPoint::Affine { x, v }, multiplicity));
                }
            }
        } else {
            let slope = f.mul(f.neg(line.a), f.inverse(line.b)?);
            let intercept = f.mul(f.neg(line.c), f.inverse(line.b)?);
            // Compute (m*x+n)^4 by counted polynomial products, then subtract rhs.
            let linear = vec![intercept, slope];
            let mut fourth = vec![1];
            for _ in 0..4 {
                let mut product = vec![0; fourth.len() + 1];
                for (i, &u) in fourth.iter().enumerate() {
                    for (j, &v) in linear.iter().enumerate() {
                        product[i + j] = f.add(product[i + j], f.mul(u, v));
                    }
                }
                fourth = product;
            }
            trim(&mut fourth);
            while fourth.len() < 4 {
                fourth.push(0);
            }
            fourth[0] = f.sub(fourth[0], self.elliptic.b);
            fourth[1] = f.sub(fourth[1], self.elliptic.a);
            fourth[3] = f.sub(fourth[3], 1);
            trim(&mut fourth);
            let mut polynomial = fourth;
            for x in 0..f.p {
                let v = f.add(f.mul(slope, x), intercept);
                let mut multiplicity = 0;
                while polynomial.len() > 1 && divide_root(f, &polynomial, x).is_ok() {
                    polynomial = divide_root(f, &polynomial, x)?;
                    multiplicity += 1;
                }
                if multiplicity != 0 {
                    terms.push((QuarticPoint::Affine { x, v }, multiplicity));
                }
            }
        }
        let section = LineSection { line, terms };
        self.verify_line_section(&section)?;
        Ok(section)
    }

    pub fn verify_line_section(
        &self,
        section: &LineSection<QuarticPoint, QuarticLine>,
    ) -> Result<(), Error> {
        let f = self.field();
        let line = self.line(section.line.a, section.line.b, section.line.c)?;
        if line != section.line {
            return Err(Error::InvalidSection);
        }
        let mut polynomial;
        let expected_infinity = u8::from(line.a == 0);
        if line.b == 0 {
            if line.a == 0 {
                return Err(Error::InvalidSection);
            }
            let x = f.mul(f.neg(line.c), f.inverse(line.a)?);
            polynomial = vec![f.neg(self.elliptic.rhs(x)), 0, 0, 0, 1];
        } else {
            let slope = f.mul(f.neg(line.a), f.inverse(line.b)?);
            let intercept = f.mul(f.neg(line.c), f.inverse(line.b)?);
            let linear = vec![intercept, slope];
            polynomial = vec![1];
            for _ in 0..4 {
                let mut product = vec![0; polynomial.len() + 1];
                for (i, &u) in polynomial.iter().enumerate() {
                    for (j, &v) in linear.iter().enumerate() {
                        product[i + j] = f.add(product[i + j], f.mul(u, v));
                    }
                }
                polynomial = product;
            }
            while polynomial.len() < 4 {
                polynomial.push(0);
            }
            polynomial[0] = f.sub(polynomial[0], self.elliptic.b);
            polynomial[1] = f.sub(polynomial[1], self.elliptic.a);
            polynomial[3] = f.sub(polynomial[3], 1);
        }
        trim(&mut polynomial);
        make_monic(f, &mut polynomial)?;
        let mut infinity = 0u8;
        let mut total = 0u32;
        let mut seen = BTreeMap::<QuarticPoint, u8>::new();
        for &(point, multiplicity) in &section.terms {
            if multiplicity == 0
                || !self.contains(point)
                || seen.insert(point, multiplicity).is_some()
            {
                return Err(Error::InvalidSection);
            }
            total = total
                .checked_add(multiplicity as u32)
                .ok_or(Error::ArithmeticOverflow)?;
            match point {
                QuarticPoint::Infinity => {
                    infinity = infinity
                        .checked_add(multiplicity)
                        .ok_or(Error::ArithmeticOverflow)?
                }
                QuarticPoint::Affine { x, v } => {
                    if f.add(f.add(f.mul(line.a, x), f.mul(line.b, v)), line.c) != 0 {
                        return Err(Error::InvalidSection);
                    }
                    let root = if line.b == 0 { v } else { x };
                    for _ in 0..multiplicity {
                        polynomial = divide_root(f, &polynomial, root)?;
                    }
                }
            }
        }
        if infinity != expected_infinity
            || total != 4
            || polynomial.len() > 1
            || polynomial.first().copied().unwrap_or(0) != 1
        {
            return Err(Error::InvalidSection);
        }
        Ok(())
    }

    /// Value of a line at a reduced ramification point.  At infinity the local
    /// homogeneous value is the coefficient `a` (with `X=1`).
    fn ramification_line_value(&self, line: QuarticLine, point: QuarticPoint) -> u64 {
        match point {
            QuarticPoint::Infinity => line.a,
            QuarticPoint::Affine { x, v } => self.field().add(
                self.field()
                    .add(self.field().mul(line.a, x), self.field().mul(line.b, v)),
                line.c,
            ),
        }
    }

    fn sections_divisor(
        &self,
        sections: &[LineSection<QuarticPoint, QuarticLine>],
        generalized: bool,
    ) -> Result<Divisor<QuarticPoint>, Error> {
        let modulus = self.ramification_points();
        let mut divisor = Divisor { terms: Vec::new() };
        for section in sections {
            self.verify_line_section(section)?;
            if generalized {
                let mut values = modulus.iter().map(|&point| {
                    if section.terms.iter().any(|&(p, _)| p == point) {
                        return Err(Error::NotGeneralizedPrincipal);
                    }
                    Ok(self.ramification_line_value(section.line, point))
                });
                let first = values
                    .next()
                    .transpose()?
                    .ok_or(Error::UnsupportedConstruction)?;
                if first == 0 {
                    return Err(Error::NotGeneralizedPrincipal);
                }
                for value in values {
                    if value? != first {
                        return Err(Error::NotGeneralizedPrincipal);
                    }
                }
            }
            let mut section_terms = section
                .terms
                .iter()
                .map(|&(p, n)| (p, -(n as i64)))
                .collect::<Vec<_>>();
            // The smooth plane quartic has a single inflectional infinity and
            // div(line) = section - 4*Infinity.
            section_terms.push((QuarticPoint::Infinity, 4));
            divisor = divisor.added(&Divisor {
                terms: section_terms,
            })?;
        }
        Ok(divisor)
    }

    /// Principal relation in the generalized Jacobian for the reduced rational
    /// ramification modulus.  Empty sections certify only the zero relation.
    pub fn verify_generalized_relation(
        &self,
        terms: &[(QuarticPoint, i64)],
        sections: &[LineSection<QuarticPoint, QuarticLine>],
    ) -> Result<(), Error> {
        let left = self.validate_divisor(&Divisor {
            terms: terms.to_vec(),
        })?;
        if left
            .added(&self.sections_divisor(sections, true)?)?
            .is_zero()?
        {
            Ok(())
        } else {
            Err(Error::NonPrincipalRelation)
        }
    }

    fn sections_divisor_signed(
        &self,
        sections: &[(LineSection<QuarticPoint, QuarticLine>, i64)],
        generalized: bool,
    ) -> Result<Divisor<QuarticPoint>, Error> {
        let mut divisor = Divisor { terms: Vec::new() };
        for (section, sign) in sections {
            let contribution = self.sections_divisor(std::slice::from_ref(section), generalized)?;
            let signed = Divisor {
                terms: contribution
                    .terms
                    .into_iter()
                    .map(|(p, n)| {
                        n.checked_mul(*sign)
                            .map(|coefficient| (p, coefficient))
                            .ok_or(Error::ArithmeticOverflow)
                    })
                    .collect::<Result<Vec<_>, Error>>()?,
            };
            divisor = divisor.added(&signed)?;
        }
        Ok(divisor)
    }

    /// Exact anti-invariant relation with signed ordinary (or optionally
    /// generalized) principal witnesses.  This is a constraint verifier, not a
    /// Prym solver.
    pub fn verify_prym_constraint_signed(
        &self,
        terms: &[(QuarticPoint, i64)],
        sections: &[(LineSection<QuarticPoint, QuarticLine>, i64)],
        reduced_ramification_modulus: bool,
    ) -> Result<(), Error> {
        let relation = self
            .validate_divisor(&Divisor {
                terms: terms.to_vec(),
            })?
            .added(&self.sections_divisor_signed(sections, reduced_ramification_modulus)?)?;
        self.check_anti_invariant_relation(&relation)
    }

    /// Exact anti-invariant relation with ordinary (or optionally generalized)
    /// principal witnesses.  This is a constraint verifier, not a Prym solver.
    pub fn verify_prym_constraint(
        &self,
        terms: &[(QuarticPoint, i64)],
        sections: &[LineSection<QuarticPoint, QuarticLine>],
        reduced_ramification_modulus: bool,
    ) -> Result<(), Error> {
        let relation = self
            .validate_divisor(&Divisor {
                terms: terms.to_vec(),
            })?
            .added(&self.sections_divisor(sections, reduced_ramification_modulus)?)?;
        self.check_anti_invariant_relation(&relation)
    }

    fn check_anti_invariant_relation(&self, relation: &Divisor<QuarticPoint>) -> Result<(), Error> {
        if relation.degree()? != 0 {
            return Err(Error::NonPrincipalRelation);
        }
        let conjugate = Divisor {
            terms: relation
                .terms
                .iter()
                .map(|&(p, n)| Ok((self.deck(p)?, n)))
                .collect::<Result<Vec<_>, Error>>()?,
        };
        if relation.added(&conjugate)?.is_zero()? {
            Ok(())
        } else {
            Err(Error::NotAntiInvariant)
        }
    }

    /// Higher multiplicity moduli need local jets at every modulus point and a
    /// broader function representation; they are intentionally not guessed.
    pub fn verify_higher_order_generalized_relation(&self) -> Result<(), Error> {
        Err(Error::UnsupportedConstruction)
    }

    pub fn jet(&self, x: Dual, v: Dual) -> Result<QuarticJet, Error> {
        let jet = QuarticJet { x, v };
        self.validate_jet(jet)?;
        Ok(jet)
    }

    pub fn validate_jet(&self, jet: QuarticJet) -> Result<(), Error> {
        let f = self.field();
        f.canonical(jet.x.value)?;
        f.canonical(jet.x.derivative)?;
        f.canonical(jet.v.value)?;
        f.canonical(jet.v.derivative)?;
        let point = QuarticPoint::Affine {
            x: jet.x.value,
            v: jet.v.value,
        };
        if !self.contains(point) {
            return Err(Error::InvalidPoint);
        }
        // d(v^4-f(x)) = 4*v^3 dv-f'(x) dx.
        let residual = jet.v.pow(f, 4).sub(&f, &self.elliptic_rhs_jet(jet.x));
        if residual.value == 0 && residual.derivative == 0 {
            Ok(())
        } else {
            Err(Error::InvalidPoint)
        }
    }

    fn elliptic_rhs_jet(&self, x: Dual) -> Dual {
        let f = self.field();
        x.pow(f, 3)
            .add(f, &x.mul(f, &Dual::constant(self.elliptic.a)))
            .add(f, &Dual::constant(self.elliptic.b))
    }

    pub fn map_jet(&self, jet: QuarticJet) -> Result<EllipticJet, Error> {
        self.validate_jet(jet)?;
        Ok(EllipticJet {
            x: jet.x,
            y: jet.v.mul(self.field(), &jet.v),
        })
    }
}

/// First-order dual number `value + derivative*epsilon`, `epsilon^2=0`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Dual {
    pub value: u64,
    pub derivative: u64,
}

impl Dual {
    pub fn constant(value: u64) -> Self {
        Self {
            value,
            derivative: 0,
        }
    }

    pub fn new(value: u64, derivative: u64) -> Self {
        Self { value, derivative }
    }

    pub fn add(self, field: &PrimeField, other: &Self) -> Self {
        Self {
            value: field.add(self.value, other.value),
            derivative: field.add(self.derivative, other.derivative),
        }
    }

    pub fn sub(self, field: &PrimeField, other: &Self) -> Self {
        Self {
            value: field.sub(self.value, other.value),
            derivative: field.sub(self.derivative, other.derivative),
        }
    }

    pub fn mul(self, field: &PrimeField, other: &Self) -> Self {
        Self {
            value: field.mul(self.value, other.value),
            derivative: field.add(
                field.mul(self.value, other.derivative),
                field.mul(self.derivative, other.value),
            ),
        }
    }

    pub fn square(self, field: &PrimeField) -> Self {
        self.mul(field, &self)
    }

    pub fn pow(self, field: &PrimeField, mut exponent: u64) -> Self {
        let mut base = self;
        let mut out = Self::constant(1);
        while exponent != 0 {
            if exponent & 1 != 0 {
                out = out.mul(field, &base);
            }
            exponent >>= 1;
            if exponent != 0 {
                base = base.square(field);
            }
        }
        out
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct QuarticJet {
    pub x: Dual,
    pub v: Dual,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EllipticJet {
    pub x: Dual,
    pub y: Dual,
}

impl EllipticJet {
    pub fn point(self) -> EllipticPoint {
        EllipticPoint::Affine {
            x: self.x.value,
            y: self.y.value,
        }
    }
}

/// Infinity has a different local uniformizer and is deliberately not coerced
/// into the affine `(x,v)` jet chart.
pub fn infinity_jet() -> Result<QuarticJet, Error> {
    Err(Error::UnsupportedInfinityJet)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cover() -> BiellipticQuarticCover {
        BiellipticQuarticCover::new(11, 2, 2).unwrap()
    }

    #[test]
    fn field_kat_and_counts() {
        let f = PrimeField::new(11).unwrap();
        f.reset_ops();
        assert_eq!(f.add(10, 4), 3);
        assert_eq!(f.sub(2, 5), 8);
        assert_eq!(f.mul(9, 9), 4);
        assert_eq!(f.inverse(3).unwrap(), 4);
        assert_eq!(f.legendre(4).unwrap(), 1);
        assert_eq!(f.legendre(2).unwrap(), -1);
        let root = f.sqrt(4).unwrap();
        assert!(root == 2 || root == 9);
        assert_eq!(f.square(root), 4);
        let ops = f.ops();
        assert_eq!(ops.adds, 2);
        assert_eq!(ops.muls, 22);
        assert_eq!(ops.inversions, 1);
        assert_eq!(ops.legendre_tests, 3);
        assert_eq!(ops.square_roots, 1);
    }

    #[test]
    fn explicit_cover_fiber_norm_and_ramification() {
        let c = cover();
        let p = QuarticPoint::Affine { x: 9, v: 1 };
        let q = c.deck(p).unwrap();
        assert_eq!(q, QuarticPoint::Affine { x: 9, v: 10 });
        assert_eq!(c.map(p).unwrap(), EllipticPoint::Affine { x: 9, y: 1 });
        assert!(c.map_has_degree_two_kernel(p).unwrap());
        let d = Divisor {
            terms: vec![(p, 1), (q, -1)],
        };
        assert!(c.deck_kernel(&d).unwrap());
        assert!(c.norm(&d).unwrap().is_zero().unwrap());
        assert!(c.pushforward(&d).unwrap().is_zero().unwrap());
        assert!(c.check_ramification(QuarticPoint::Infinity).unwrap());
        assert_eq!(c.ramification_points(), vec![QuarticPoint::Infinity]);
        assert!(!c.check_ramification(p).unwrap());
    }

    #[test]
    fn elliptic_arbitrary_target_line_relation() {
        let c = cover();
        let e = c.elliptic();
        let p = EllipticPoint::Affine { x: 9, y: 1 };
        let q = EllipticPoint::Affine { x: 9, y: 10 };
        // Vertical line X=9 has divisor (9,1)+(9,10)-2O.
        let section = e.line_section(e.line(1, 0, 2).unwrap()).unwrap();
        e.verify_arbitrary_target_relation(
            EllipticPoint::Infinity,
            -2,
            &[(p, 1), (q, 1)],
            &[section.clone()],
        )
        .unwrap();
        assert_eq!(
            e.verify_arbitrary_target_relation(p, 1, &[(q, 1)], &[section]),
            Err(Error::NonPrincipalRelation)
        );
    }

    #[test]
    fn nonidentity_arbitrary_target_relation() {
        let c = cover();
        let e = c.elliptic();
        let section = (0..11)
            .flat_map(|a| (0..11).flat_map(move |b| (0..11).map(move |cc| (a, b, cc))))
            .filter(|&(_, b, _)| b != 0)
            .find_map(|(a, b, cc)| {
                e.line_section(e.line(a, b, cc).unwrap())
                    .ok()
                    .filter(|section| {
                        matches!(
                            section.terms.last(),
                            Some((EllipticPoint::Affine { .. }, _))
                        )
                    })
            })
            .expect("a split nonvertical elliptic line");
        let (target, target_multiplicity) = section.terms.last().copied().unwrap();
        let target = match target {
            EllipticPoint::Affine { .. } => target,
            EllipticPoint::Infinity => panic!("nonvertical section cannot contain infinity"),
        };
        let mut terms = section.terms[..section.terms.len() - 1]
            .iter()
            .map(|&(p, n)| (p, n as i64))
            .collect::<Vec<_>>();
        terms.push((EllipticPoint::Infinity, -3));
        e.verify_arbitrary_target_relation(target, target_multiplicity as i64, &terms, &[section])
            .unwrap();
    }

    #[test]
    fn quartic_section_and_tamper_rejection() {
        let c = cover();
        let section = (0..11)
            .flat_map(|a| (0..11).flat_map(move |b| (0..11).map(move |cc| (a, b, cc))))
            .filter(|&(a, b, cc)| a != 0 || b != 0 || cc != 0)
            .find_map(|(a, b, cc)| c.line_section(c.line(a, b, cc).unwrap()).ok())
            .expect("a split rational line section");
        assert_eq!(section.terms.iter().map(|(_, n)| *n as u32).sum::<u32>(), 4);
        c.verify_line_section(&section).unwrap();
        let mut bad = section;
        bad.terms[0].1 += 1;
        assert!(c.verify_line_section(&bad).is_err());
    }

    #[test]
    fn generalized_and_prym_constraints() {
        let c = BiellipticQuarticCover::new(19, 2, 2).unwrap();
        assert!(c
            .ramification_points()
            .contains(&QuarticPoint::Affine { x: 14, v: 0 }));
        // X+b*V-13 has value 1 at infinity and at (14,0).  Select a
        // completely split line; non-split substitutions must not certify.
        let (b, a) = (0..19)
            .find_map(|b| {
                let line = c.line(1, b, 6).unwrap();
                c.line_section(line).ok().map(|section| (b, section))
            })
            .expect("a split generalized-Jacobian witness");
        let deck_line = c.line(1, (19 - b) % 19, 6).unwrap();
        let b = c.line_section(deck_line).unwrap();
        let mut principal = a
            .terms
            .iter()
            .map(|&(p, n)| (p, n as i64))
            .collect::<Vec<_>>();
        principal.push((QuarticPoint::Infinity, -4));
        c.verify_generalized_relation(&principal, &[a.clone()])
            .unwrap();
        c.verify_prym_constraint_signed(&[], &[(a.clone(), 1), (b, -1)], true)
            .unwrap();
        assert_eq!(
            c.verify_prym_constraint(&[], &[a], false),
            Err(Error::NotAntiInvariant)
        );
        assert_eq!(
            c.verify_higher_order_generalized_relation(),
            Err(Error::UnsupportedConstruction)
        );
    }

    #[test]
    fn dual_jet_kat_and_bad_tangent() {
        let c = cover();
        let jet = c.jet(Dual::new(9, 1), Dual::new(1, 9)).unwrap();
        let image = c.map_jet(jet).unwrap();
        assert_eq!(image.x, Dual::new(9, 1));
        assert_eq!(image.y, Dual::new(1, 7));
        assert_eq!(
            image.point(),
            c.map(QuarticPoint::Affine { x: 9, v: 1 }).unwrap()
        );
        assert!(c.jet(Dual::new(9, 1), Dual::new(1, 8)).is_err());
        assert_eq!(infinity_jet(), Err(Error::UnsupportedInfinityJet));
    }

    #[test]
    fn invalid_inputs_are_rejected() {
        assert!(PrimeField::new(15).is_err());
        assert!(BiellipticQuarticCover::new(7, 2, 2).is_err());
        let c = cover();
        assert!(!c.contains(QuarticPoint::Affine { x: 2, v: 2 }));
        assert_eq!(c.field().inverse(0), Err(Error::DivisionByZero));
        assert_eq!(c.field().sqrt(2), Err(Error::Nonsquare));
        let d = Divisor {
            terms: vec![
                (QuarticPoint::Infinity, i64::MAX),
                (QuarticPoint::Infinity, 1),
            ],
        };
        assert_eq!(d.normalized(), Err(Error::ArithmeticOverflow));
    }
}
