//! Twisted μ4 coordinates for ordinary binary Weierstrass curves.
//!
//! Kohel, *Twisted μ4-normal form for elliptic curves*, Corollary 10 and
//! Theorem 16. The model is `X0² + b X2² = X1 X3 + a X0 X2`,
//! `X1² + X3² = X0 X2`, with identity `(1:1:0:1)`.
//!
//! This is variable-time reference arithmetic. It uses both addition laws
//! to handle their exceptional divisors, and does not implement the paper's
//! constant-time Montgomery ladder or claim its operation counts.
//!
//! ```text
//! use cryptanalysis_suite::binary_ecc::{curve::BinaryCurve, mu4::TwistedMu4};
//! use num_bigint::BigUint;
//! let curve = BinaryCurve::sect163r2();
//! let model = TwistedMu4::new(&curve).unwrap();
//! let p = model.from_weierstrass(&curve.generator).unwrap();
//! let twice = model.scalar_mul(&p, &BigUint::from(2u8)).unwrap();
//! assert_eq!(model.to_weierstrass(&twice).unwrap(),
//!            model.to_weierstrass(&model.double(&p).unwrap()).unwrap());
//! ```

use super::curve::{BinaryCurve, BinaryPoint};
use super::f2m::F2mElement;
use num_bigint::BigUint;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Mu4Error {
    InvalidCurve,
    FieldMismatch,
    InvalidPoint,
}

impl std::fmt::Display for Mu4Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}
impl std::error::Error for Mu4Error {}

/// A nonzero projective point. Equality of the stored tuples is not
/// projective equality; use [`TwistedMu4::equivalent`].
#[derive(Clone, Debug)]
pub struct Mu4Point {
    coordinates: [F2mElement; 4],
}

impl Mu4Point {
    pub fn coordinates(&self) -> &[F2mElement; 4] {
        &self.coordinates
    }
}

/// A coordinate model tied to the parameters of an existing binary curve.
/// As in `F2mElement`, the caller supplies an irreducible field polynomial.
/// Field elements carry a degree but not their modulus; callers must use
/// the curve's polynomial when constructing all elements of a point.
pub struct TwistedMu4<'a> {
    curve: &'a BinaryCurve,
}

impl<'a> TwistedMu4<'a> {
    pub fn new(curve: &'a BinaryCurve) -> Result<Self, Mu4Error> {
        if curve.m < 2
            || curve.irreducible.degree != curve.m
            || curve.irreducible.low_terms.iter().any(|&i| i >= curve.m)
            || curve.a.m_value() != curve.m
            || curve.b.m_value() != curve.m
            || curve.b.is_zero()
        {
            return Err(Mu4Error::InvalidCurve);
        }
        Ok(Self { curve })
    }

    fn mul(&self, x: &F2mElement, y: &F2mElement) -> F2mElement {
        x.mul(y, &self.curve.irreducible)
    }
    fn sq(&self, x: &F2mElement) -> F2mElement {
        x.square(&self.curve.irreducible)
    }

    /// Validate a nonzero projective tuple against both defining quadrics.
    pub fn point(&self, coordinates: [F2mElement; 4]) -> Result<Mu4Point, Mu4Error> {
        let p = Mu4Point { coordinates };
        self.check(&p)?;
        Ok(p)
    }

    fn check(&self, p: &Mu4Point) -> Result<(), Mu4Error> {
        let [x0, x1, x2, x3] = &p.coordinates;
        if p.coordinates.iter().any(|x| x.m_value() != self.curve.m) {
            return Err(Mu4Error::FieldMismatch);
        }
        if p.coordinates.iter().all(F2mElement::is_zero) {
            return Err(Mu4Error::InvalidPoint);
        }
        let x0x2 = self.mul(x0, x2);
        let lhs = self.sq(x0).add(&self.mul(&self.curve.b, &self.sq(x2)));
        let rhs = self.mul(x1, x3).add(&self.mul(&self.curve.a, &x0x2));
        if lhs != rhs || self.sq(x1).add(&self.sq(x3)) != x0x2 {
            return Err(Mu4Error::InvalidPoint);
        }
        Ok(())
    }

    pub fn identity(&self) -> Mu4Point {
        let one = F2mElement::one(self.curve.m);
        Mu4Point {
            coordinates: [
                one.clone(),
                one.clone(),
                F2mElement::zero(self.curve.m),
                one,
            ],
        }
    }

    /// Convert a checked Weierstrass point to μ4 coordinates.
    pub fn from_weierstrass(&self, p: &BinaryPoint) -> Result<Mu4Point, Mu4Error> {
        match p {
            BinaryPoint::Infinity => Ok(self.identity()),
            BinaryPoint::Affine { x, y } => {
                if x.m_value() != self.curve.m || y.m_value() != self.curve.m {
                    return Err(Mu4Error::FieldMismatch);
                }
                if !self.curve.is_on_curve(p) {
                    return Err(Mu4Error::InvalidPoint);
                }
                let x2 = self.sq(x);
                let x2y = x2.add(y);
                self.point([x2, x2y.clone(), F2mElement::one(self.curve.m), x2y.add(x)])
            }
        }
    }

    /// Convert to the affine Weierstrass model, including the identity.
    pub fn to_weierstrass(&self, p: &Mu4Point) -> Result<BinaryPoint, Mu4Error> {
        self.check(p)?;
        let [x0, x1, x2, x3] = &p.coordinates;
        if x2.is_zero() {
            return Ok(BinaryPoint::Infinity);
        }
        let inv = x2
            .flt_inverse(&self.curve.irreducible)
            .ok_or(Mu4Error::InvalidCurve)?;
        Ok(BinaryPoint::Affine {
            x: self.mul(&x1.add(x3), &inv),
            y: self.mul(&x0.add(x1), &inv),
        })
    }

    /// Compare projective points without inversion.
    pub fn equivalent(&self, p: &Mu4Point, q: &Mu4Point) -> Result<bool, Mu4Error> {
        self.check(p)?;
        self.check(q)?;
        let pivot = p
            .coordinates
            .iter()
            .position(|x| !x.is_zero())
            .ok_or(Mu4Error::InvalidPoint)?;
        Ok((0..4).all(|i| {
            self.mul(&p.coordinates[i], &q.coordinates[pivot])
                == self.mul(&q.coordinates[i], &p.coordinates[pivot])
        }))
    }

    pub fn negate(&self, p: &Mu4Point) -> Result<Mu4Point, Mu4Error> {
        self.check(p)?;
        let [x0, x1, x2, x3] = &p.coordinates;
        Ok(Mu4Point {
            coordinates: [x0.clone(), x3.clone(), x2.clone(), x1.clone()],
        })
    }

    // Computes (uv + wz, uz + wv) with three multiplications.
    fn cross_pair(
        &self,
        u: &F2mElement,
        w: &F2mElement,
        v: &F2mElement,
        z: &F2mElement,
    ) -> (F2mElement, F2mElement) {
        let uv = self.mul(u, v);
        let wz = self.mul(w, z);
        let first = uv.add(&wz);
        let second = self.mul(&u.add(w), &v.add(z)).add(&first);
        (first, second)
    }

    /// Complete addition using the two complementary projective laws.
    pub fn add(&self, p: &Mu4Point, q: &Mu4Point) -> Result<Mu4Point, Mu4Error> {
        self.check(p)?;
        self.check(q)?;
        let [x0, x1, x2, x3] = &p.coordinates;
        let [y0, y1, y2, y3] = &q.coordinates;
        let v = self.mul(&x1.add(x3), &y1.add(y3));
        // s0 is exceptional when the inputs coincide. The complementary s2
        // law is defined there; test the whole tuple, not a single coordinate.
        let u13 = self.mul(x1, y3);
        let u31 = self.mul(x3, y1);
        let u02 = self.mul(x0, y2);
        let u20 = self.mul(x2, y0);
        let t = self.mul(&self.curve.a, &self.mul(&v, &u02.add(&u20)));
        let (z1, z3) = self.cross_pair(&u02, &u20, &u31, &u13);
        let s0 = [
            self.sq(&u13.add(&u31)),
            z1.add(&t),
            self.sq(&u02.add(&u20)),
            z3.add(&t),
        ];
        if s0.iter().any(|x| !x.is_zero()) {
            return Ok(Mu4Point { coordinates: s0 });
        }
        let u00 = self.mul(x0, y0);
        let u22 = self.mul(&self.curve.b, &self.mul(x2, y2));
        let u11 = self.mul(x1, y1);
        let u33 = self.mul(x3, y3);
        let t = self.mul(&self.curve.a, &self.mul(&v, &u00.add(&u22)));
        let (z1, z3) = self.cross_pair(&u00, &u22, &u11, &u33);
        self.point([
            self.sq(&u00.add(&u22)),
            z1.add(&t),
            self.sq(&u11.add(&u33)),
            z3.add(&t),
        ])
    }

    /// Doubling via the diagonal of the complementary addition law.
    pub fn double(&self, p: &Mu4Point) -> Result<Mu4Point, Mu4Error> {
        self.check(p)?;
        let [x0, x1, x2, x3] = &p.coordinates;
        let u00 = self.sq(x0);
        let u22 = self.mul(&self.curve.b, &self.sq(x2));
        let u11 = self.sq(x1);
        let u33 = self.sq(x3);
        let sum = u00.add(&u22);
        let v = u11.add(&u33);
        let t = self.mul(&self.curve.a, &self.mul(&sum, &v));
        let (z1, z3) = self.cross_pair(&u00, &u22, &u11, &u33);
        Ok(Mu4Point {
            coordinates: [self.sq(&sum), z1.add(&t), self.sq(&v), z3.add(&t)],
        })
    }

    /// Variable-time double-and-add; the scalar may be zero.
    pub fn scalar_mul(&self, p: &Mu4Point, k: &BigUint) -> Result<Mu4Point, Mu4Error> {
        self.check(p)?;
        let mut acc = self.identity();
        for i in (0..k.bits()).rev() {
            acc = self.double(&acc)?;
            if k.bit(i) {
                acc = self.add(&acc, p)?;
            }
        }
        Ok(acc)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::binary_ecc::curve::{point_add, point_double, scalar_mul};
    use crate::binary_ecc::f2m::IrreduciblePoly;

    fn element(v: u32, m: u32) -> F2mElement {
        F2mElement::from_biguint(&BigUint::from(v), m)
    }
    fn toy(m: u32, terms: &[u32], a: u32, b: u32) -> BinaryCurve {
        BinaryCurve {
            m,
            irreducible: IrreduciblePoly {
                degree: m,
                low_terms: terms.to_vec(),
            },
            a: element(a, m),
            b: element(b, m),
            generator: BinaryPoint::Infinity,
            order: BigUint::from(1u8),
            cofactor: BigUint::from(1u8),
        }
    }
    fn points(curve: &BinaryCurve) -> Vec<BinaryPoint> {
        let mut result = vec![BinaryPoint::Infinity];
        for x in 0..(1 << curve.m) {
            for y in 0..(1 << curve.m) {
                let p = BinaryPoint::Affine {
                    x: element(x, curve.m),
                    y: element(y, curve.m),
                };
                if curve.is_on_curve(&p) {
                    result.push(p);
                }
            }
        }
        result
    }
    fn exercise(curve: &BinaryCurve) {
        let model = TwistedMu4::new(curve).unwrap();
        let points = points(curve);
        for p in &points {
            let mp = model.from_weierstrass(p).unwrap();
            assert_eq!(model.to_weierstrass(&mp).unwrap(), *p);
            let scale = element(2, curve.m);
            let scaled = model
                .point(std::array::from_fn(|i| {
                    model.mul(&mp.coordinates[i], &scale)
                }))
                .unwrap();
            assert!(model.equivalent(&mp, &scaled).unwrap());
            assert_eq!(
                model
                    .to_weierstrass(&model.double(&scaled).unwrap())
                    .unwrap(),
                point_double(curve, p)
            );
            let minus = model.negate(&mp).unwrap();
            assert_eq!(
                model
                    .to_weierstrass(&model.add(&mp, &minus).unwrap())
                    .unwrap(),
                BinaryPoint::Infinity
            );
            for q in &points {
                let mq = model.from_weierstrass(q).unwrap();
                assert_eq!(
                    model
                        .to_weierstrass(&model.add(&scaled, &mq).unwrap())
                        .unwrap(),
                    point_add(curve, p, q),
                    "p={p:?} q={q:?} a={:?} b={:?}",
                    curve.a,
                    curve.b
                );
            }
            for k in 0..=8u32 {
                let k = BigUint::from(k);
                assert_eq!(
                    model
                        .to_weierstrass(&model.scalar_mul(&mp, &k).unwrap())
                        .unwrap(),
                    scalar_mul(curve, p, &k)
                );
            }
        }
    }
    #[test]
    fn exhaustive_small_fields_and_twists() {
        for a in 0..4 {
            for b in 1..4 {
                exercise(&toy(2, &[0, 1], a, b));
            }
        }
        for a in 0..8 {
            exercise(&toy(3, &[0, 1], a, 3));
        }
    }
    #[test]
    fn rejects_invalid_inputs() {
        let curve = toy(3, &[0, 1], 1, 1);
        let model = TwistedMu4::new(&curve).unwrap();
        let zero = F2mElement::zero(3);
        assert_eq!(
            model
                .point([zero.clone(), zero.clone(), zero.clone(), zero])
                .unwrap_err(),
            Mu4Error::InvalidPoint
        );
        assert_eq!(
            model
                .from_weierstrass(&BinaryPoint::Affine {
                    x: element(0, 3),
                    y: element(0, 3)
                })
                .unwrap_err(),
            Mu4Error::InvalidPoint
        );
        assert!(TwistedMu4::new(&toy(3, &[0, 1], 1, 0)).is_err());
        assert!(model
            .point(std::array::from_fn(|_| F2mElement::one(4)))
            .is_err());
    }
    #[test]
    fn sect163_generators_and_scalars() {
        for curve in [BinaryCurve::sect163k1(), BinaryCurve::sect163r2()] {
            let model = TwistedMu4::new(&curve).unwrap();
            let p = model.from_weierstrass(&curve.generator).unwrap();
            for k in [0u32, 1, 2, 3, 5, 17] {
                let k = BigUint::from(k);
                assert_eq!(
                    model
                        .to_weierstrass(&model.scalar_mul(&p, &k).unwrap())
                        .unwrap(),
                    scalar_mul(&curve, &curve.generator, &k)
                );
            }
            assert_eq!(
                model
                    .to_weierstrass(&model.scalar_mul(&p, &curve.order).unwrap())
                    .unwrap(),
                BinaryPoint::Infinity
            );
        }
    }
}
