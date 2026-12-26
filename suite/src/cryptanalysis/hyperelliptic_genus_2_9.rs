//! Checked hyperelliptic models of genus `2..=9`.
//!
//! The model is `C : y^2 = f(x)` over an odd-characteristic finite field,
//! with `f` squarefree and either `deg f = 2g + 1` (one geometric point at
//! infinity) or `deg f = 2g + 2` (two geometric points at infinity).  Odd
//! degree models are required to be monic so that their Jacobian arithmetic
//! can use [`crate::highgenus::cantor`] directly.  Even degree models accept
//! a non-monic leading coefficient and expose model, point, and affine
//! Mumford-pair checks, but **not** a two-infinity Jacobian group law.
//!
//! This is deliberately a small structural and verification layer, not a
//! classification of low-genus curves.  In particular, a hyperelliptic model
//! has gonality two and is not trigonal in the usual base-point-free,
//! minimal-gonality sense.  A hyperelliptic curve can be bielliptic only for
//! `g <= 5`; "possible" does not mean that every curve in those genera is
//! bielliptic.  Non-hyperelliptic plane-quartic and trigonal models are
//! outside this module.

use num_bigint::BigUint;

use crate::highgenus::cantor::{Divisor, HyperellipticCurve};
use crate::highgenus::fp::{field_ops, Fp};
use crate::highgenus::poly::Poly;
use crate::highgenus::{HgError, JacobianGroup};

/// Smallest genus accepted by this module.
pub const MIN_GENUS: u32 = 2;
/// Largest genus accepted by this module.
pub const MAX_GENUS: u32 = 9;

/// A checked genus tag, preventing a model from being passed to an API for a
/// different genus merely because its polynomial degree was not inspected.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum GenusTag {
    G2,
    G3,
    G4,
    G5,
    G6,
    G7,
    G8,
    G9,
}

impl GenusTag {
    pub const ALL: [Self; 8] = [
        Self::G2,
        Self::G3,
        Self::G4,
        Self::G5,
        Self::G6,
        Self::G7,
        Self::G8,
        Self::G9,
    ];

    pub const fn genus(self) -> u32 {
        match self {
            Self::G2 => 2,
            Self::G3 => 3,
            Self::G4 => 4,
            Self::G5 => 5,
            Self::G6 => 6,
            Self::G7 => 7,
            Self::G8 => 8,
            Self::G9 => 9,
        }
    }

    pub const fn metadata(self) -> StructuralMetadata {
        let genus = self.genus();
        StructuralMetadata {
            genus,
            geometric_weierstrass_points: 2 * genus + 2,
            hyperelliptic_bielliptic_possible: genus <= 5,
            trigonal: TrigonalStatus::HyperellipticGonalityTwo,
            full_classification: false,
        }
    }
}

impl TryFrom<u32> for GenusTag {
    type Error = HgError;

    fn try_from(genus: u32) -> Result<Self, Self::Error> {
        match genus {
            2 => Ok(Self::G2),
            3 => Ok(Self::G3),
            4 => Ok(Self::G4),
            5 => Ok(Self::G5),
            6 => Ok(Self::G6),
            7 => Ok(Self::G7),
            8 => Ok(Self::G8),
            9 => Ok(Self::G9),
            _ => Err(HgError::Unsupported("genus is restricted to 2..=9")),
        }
    }
}

impl From<GenusTag> for u32 {
    fn from(tag: GenusTag) -> Self {
        tag.genus()
    }
}

/// The two smooth affine degree models.  This says nothing about whether the
/// points at infinity are rational over the coefficient field.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ModelDegree {
    Odd,
    Even,
}

/// Structural facts that follow from the hyperelliptic model, deliberately
/// not a complete classification of curves of the tagged genus.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct StructuralMetadata {
    pub genus: u32,
    /// Number of branch points over an algebraic closure, including infinity
    /// exactly in the odd-degree case.
    pub geometric_weierstrass_points: u32,
    /// Possibility of a degree-two map to an elliptic curve for a
    /// **hyperelliptic** curve.  This is not an assertion about the current
    /// curve, and bielliptic non-hyperelliptic curves occur in higher genera.
    pub hyperelliptic_bielliptic_possible: bool,
    pub trigonal: TrigonalStatus,
    /// Always false: this metadata is not a moduli or automorphism
    /// classification.
    pub full_classification: bool,
}

/// Distinguishes hyperellipticity from the separate trigonal family.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TrigonalStatus {
    /// There is a base-point-free `g^1_2`; the gonality is two, not three.
    /// Adding a base point to obtain a `g^1_3` does not make the curve
    /// trigonal in the standard minimal-gonality sense.
    HyperellipticGonalityTwo,
}

/// Work performed by one checked operation.
///
/// Multiplications and inversions come from the high-genus field counters;
/// additions, allocations, and memory traffic are not assigned fictitious
/// costs.  Group operations are Cantor additions/doublings only.  Validation
/// and rejected relation identities remain in the field-operation counts.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct CostCounters {
    pub group_operations: u64,
    pub field_multiplications: u64,
    pub field_inversions: u64,
}

impl CostCounters {
    fn between(
        field_before: crate::highgenus::fp::FieldOps,
        field_after: crate::highgenus::fp::FieldOps,
        group_before: u64,
        group_after: u64,
    ) -> Self {
        let field = field_after.since(field_before);
        Self {
            group_operations: group_after.wrapping_sub(group_before),
            field_multiplications: field.mul,
            field_inversions: field.inv,
        }
    }
}

/// A value together with the work used to produce or check it.
#[derive(Clone, Debug)]
pub struct Counted<T> {
    pub value: T,
    pub costs: CostCounters,
}

/// Rational and geometric Weierstrass-point counts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WeierstrassPointCount {
    /// Always `2g + 2` for a nonsingular model over an algebraic closure.
    pub geometric: u32,
    /// Affine roots of `f` over the coefficient field.
    pub rational_affine: u64,
    /// One for odd degree, zero for even degree.
    pub rational_at_infinity: u32,
    /// `rational_affine + rational_at_infinity`.
    pub rational_total: u64,
    /// Rational points at infinity on the smooth model: one for odd degree;
    /// for even degree, two when the leading coefficient is a square and zero
    /// otherwise.  These are not additional Weierstrass points in even degree.
    pub rational_points_at_infinity: u32,
}

/// A checked, genus-tagged hyperelliptic model.
#[derive(Clone, Debug)]
pub struct HyperellipticModel {
    field: Fp,
    f: Poly,
    tag: GenusTag,
    degree: ModelDegree,
    odd_curve: Option<HyperellipticCurve>,
}

impl HyperellipticModel {
    /// Construct a model and infer its degree parity from `f`.
    pub fn new(field: Fp, genus: u32, f: Poly) -> Result<Self, HgError> {
        Self::with_tag(field, GenusTag::try_from(genus)?, f)
    }

    /// Construct a model with an explicit genus tag.
    pub fn with_tag(field: Fp, tag: GenusTag, f: Poly) -> Result<Self, HgError> {
        let expected_odd = 2 * tag.genus() as usize + 1;
        match f.degree() {
            Some(d) if d == expected_odd => Self::odd_with_tag(field, tag, f),
            Some(d) if d == expected_odd + 1 => Self::even_with_tag(field, tag, f),
            _ => Err(HgError::BadCurve(
                "deg f must be 2g+1 or 2g+2 for the supplied genus",
            )),
        }
    }

    /// Construct an odd-degree model, inferring `g = (deg f - 1)/2`.
    pub fn odd_degree(field: Fp, f: Poly) -> Result<Self, HgError> {
        let d = f.degree().ok_or(HgError::BadCurve("f is zero"))?;
        if d < 5 || d.is_multiple_of(2) {
            return Err(HgError::BadCurve("odd model needs deg f = 2g+1 >= 5"));
        }
        let tag = GenusTag::try_from(((d - 1) / 2) as u32)?;
        Self::odd_with_tag(field, tag, f)
    }

    /// Construct an even-degree model, inferring `g = (deg f - 2)/2`.
    pub fn even_degree(field: Fp, f: Poly) -> Result<Self, HgError> {
        let d = f.degree().ok_or(HgError::BadCurve("f is zero"))?;
        if d < 6 || !d.is_multiple_of(2) {
            return Err(HgError::BadCurve("even model needs deg f = 2g+2 >= 6"));
        }
        let tag = GenusTag::try_from(((d - 2) / 2) as u32)?;
        Self::even_with_tag(field, tag, f)
    }

    fn check_field(field: &Fp) -> Result<(), HgError> {
        if !field.is_odd() {
            return Err(HgError::Unsupported(
                "characteristic two needs a y^2+h(x)y=f(x) engine",
            ));
        }
        Ok(())
    }

    fn odd_with_tag(field: Fp, tag: GenusTag, f: Poly) -> Result<Self, HgError> {
        Self::check_field(&field)?;
        let curve = HyperellipticCurve::new(field, f.clone())?;
        if curve.genus != tag.genus() {
            return Err(HgError::BadCurve("genus tag does not match deg f"));
        }
        Ok(Self {
            field,
            f,
            tag,
            degree: ModelDegree::Odd,
            odd_curve: Some(curve),
        })
    }

    fn even_with_tag(field: Fp, tag: GenusTag, f: Poly) -> Result<Self, HgError> {
        Self::check_field(&field)?;
        if f.degree() != Some(2 * tag.genus() as usize + 2) {
            return Err(HgError::BadCurve("even model needs deg f = 2g+2"));
        }
        if !f.is_squarefree(&field) {
            return Err(HgError::BadCurve("f must be squarefree"));
        }
        Ok(Self {
            field,
            f,
            tag,
            degree: ModelDegree::Even,
            odd_curve: None,
        })
    }

    pub const fn tag(&self) -> GenusTag {
        self.tag
    }

    pub const fn genus(&self) -> u32 {
        self.tag.genus()
    }

    pub const fn degree_model(&self) -> ModelDegree {
        self.degree
    }

    pub const fn field(&self) -> &Fp {
        &self.field
    }

    pub const fn f(&self) -> &Poly {
        &self.f
    }

    pub const fn metadata(&self) -> StructuralMetadata {
        self.tag.metadata()
    }

    /// The wrapped high-genus engine, absent precisely for even degree.
    pub const fn odd_curve(&self) -> Option<&HyperellipticCurve> {
        self.odd_curve.as_ref()
    }

    fn engine(&self) -> Result<&HyperellipticCurve, HgError> {
        self.odd_curve.as_ref().ok_or(HgError::Unsupported(
            "even-degree two-infinity Cantor/Mumford class arithmetic is not implemented",
        ))
    }

    /// Check whether an affine point lies on `y^2 = f(x)`.
    pub fn is_on_curve(&self, x: crate::highgenus::fp::Fe, y: crate::highgenus::fp::Fe) -> bool {
        self.field.sqr(y) == self.f.eval(x, &self.field)
    }

    /// Count rational affine branch points by exhaustive field enumeration and
    /// add the odd-model branch point at infinity.  The geometric count is
    /// always `2g+2`; no factorisation or point-counting heuristic is used.
    pub fn weierstrass_points(&self) -> Result<Counted<WeierstrassPointCount>, HgError> {
        let q = self.field.q_u64().ok_or(HgError::Unsupported(
            "rational Weierstrass enumeration requires q to fit in u64",
        ))?;
        let before = field_ops();
        let mut affine = 0u64;
        for i in 0..q {
            if self.f.eval(self.field.element(i), &self.field).is_zero() {
                affine += 1;
            }
        }
        let at_infinity = u32::from(self.degree == ModelDegree::Odd);
        let rational_points_at_infinity = match self.degree {
            ModelDegree::Odd => 1,
            ModelDegree::Even if self.field.is_square(self.f.leading()) => 2,
            ModelDegree::Even => 0,
        };
        let costs = CostCounters::between(before, field_ops(), 0, 0);
        Ok(Counted {
            value: WeierstrassPointCount {
                geometric: 2 * self.genus() + 2,
                rational_affine: affine,
                rational_at_infinity: at_infinity,
                rational_total: affine + u64::from(at_infinity),
                rational_points_at_infinity,
            },
            costs,
        })
    }

    /// Validate a reduced affine Mumford pair: `u` monic, `deg v < deg u <= g`,
    /// and `u | v^2-f`.  For even degree this is only an affine pair check, not
    /// a claim of canonical representation in a chosen two-infinity Jacobian
    /// model.
    pub fn validate_mumford(&self, d: &Divisor) -> Result<(), HgError> {
        match &self.odd_curve {
            Some(curve) => curve.validate(d),
            None => validate_even_mumford(&self.field, &self.f, self.genus(), d),
        }
    }

    /// Embed an affine point as `(x-x0,y0)`.  In odd degree this is
    /// `[P]-[infinity]`; in even degree it is only the corresponding affine
    /// Mumford pair until an infinity basis is supplied.
    pub fn point_divisor(
        &self,
        x: crate::highgenus::fp::Fe,
        y: crate::highgenus::fp::Fe,
    ) -> Result<Divisor, HgError> {
        if !self.is_on_curve(x, y) {
            return Err(HgError::BadDivisor("point is not on the curve"));
        }
        let d = Divisor {
            u: Poly::from_fe(
                vec![self.field.neg(x), crate::highgenus::fp::Fe::ONE],
                &self.field,
            ),
            v: Poly::constant(y),
        };
        self.validate_mumford(&d)?;
        Ok(d)
    }

    /// Checked Cantor addition on an odd-degree model.
    pub fn cantor_add(&self, a: &Divisor, b: &Divisor) -> Result<Counted<Divisor>, HgError> {
        self.measure_group(|curve| {
            curve.validate(a)?;
            curve.validate(b)?;
            let sum = curve.add_divisors(a, b);
            curve.validate(&sum)?;
            Ok(sum)
        })
    }

    /// Checked Cantor doubling on an odd-degree model.
    pub fn cantor_double(&self, a: &Divisor) -> Result<Counted<Divisor>, HgError> {
        self.cantor_add(a, a)
    }

    /// Checked hyperelliptic negation on an odd-degree model.  Negation is not
    /// charged as a Cantor group operation, but its field work is counted.
    pub fn cantor_neg(&self, a: &Divisor) -> Result<Counted<Divisor>, HgError> {
        self.measure_group(|curve| {
            curve.validate(a)?;
            let neg = curve.neg_divisor(a);
            curve.validate(&neg)?;
            Ok(neg)
        })
    }

    /// Checked scalar multiplication on an arbitrary supplied divisor.  No
    /// planted discrete logarithm or target relation is assumed.
    pub fn cantor_scalar_mul(
        &self,
        scalar: &BigUint,
        a: &Divisor,
    ) -> Result<Counted<Divisor>, HgError> {
        self.measure_group(|curve| {
            curve.validate(a)?;
            let result = curve.scalar_mul(scalar, a);
            curve.validate(&result)?;
            Ok(result)
        })
    }

    fn measure_group<T>(
        &self,
        operation: impl FnOnce(&HyperellipticCurve) -> Result<T, HgError>,
    ) -> Result<Counted<T>, HgError> {
        let curve = self.engine()?;
        let field_before = field_ops();
        let group_before = curve.group_ops();
        let value = operation(curve)?;
        let costs =
            CostCounters::between(field_before, field_ops(), group_before, curve.group_ops());
        Ok(Counted { value, costs })
    }

    /// Independently replay `sum c_i F_i = alpha D_1 + beta D_2` for arbitrary
    /// caller-supplied `D_1` and `D_2`.
    ///
    /// Terms must have strictly increasing column indices and nonzero signed
    /// coefficients.  This canonical relation encoding avoids treating a
    /// permuted, duplicated, or cancellation row as a distinct relation.  A
    /// false `holds` result is a checked negative, not an arithmetic error.
    pub fn verify_arbitrary_target_relation(
        &self,
        columns: &[Divisor],
        base: &Divisor,
        target: &Divisor,
        relation: &ArbitraryTargetRelation,
    ) -> Result<Counted<RelationCertificate>, HgError> {
        relation.validate_encoding(columns.len())?;
        self.measure_group(|curve| {
            for column in columns {
                curve.validate(column)?;
            }
            curve.validate(base)?;
            curve.validate(target)?;

            let mut lhs = curve.identity();
            for &(index, coefficient) in &relation.terms {
                let magnitude = BigUint::from(coefficient.unsigned_abs());
                let term = curve.scalar_mul(&magnitude, &columns[index]);
                lhs = curve.add_divisors(
                    &lhs,
                    &if coefficient < 0 {
                        curve.neg_divisor(&term)
                    } else {
                        term
                    },
                );
            }
            let rhs = curve.add_divisors(
                &curve.scalar_mul(&relation.alpha, base),
                &curve.scalar_mul(&relation.beta, target),
            );
            curve.validate(&lhs)?;
            curve.validate(&rhs)?;
            Ok(RelationCertificate {
                holds: lhs == rhs,
                lhs,
                rhs,
            })
        })
    }
}

fn validate_even_mumford(field: &Fp, f: &Poly, genus: u32, d: &Divisor) -> Result<(), HgError> {
    if d.u.is_zero() || !d.u.is_monic() {
        return Err(HgError::BadDivisor("u must be monic and nonzero"));
    }
    if d.degree() > genus as usize {
        return Err(HgError::BadDivisor("deg u exceeds the genus"));
    }
    if d.v.deg() >= d.u.deg() {
        return Err(HgError::BadDivisor("deg v must be below deg u"));
    }
    if !d.v.sqr(field).sub(f, field).rem(&d.u, field).is_zero() {
        return Err(HgError::BadDivisor("u does not divide v^2-f"));
    }
    Ok(())
}

/// A canonically encoded relation with an arbitrary base and target.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ArbitraryTargetRelation {
    /// `(column index, signed coefficient)`, strictly index-increasing and
    /// with no zero coefficient.
    pub terms: Vec<(usize, i64)>,
    pub alpha: BigUint,
    pub beta: BigUint,
}

impl ArbitraryTargetRelation {
    fn validate_encoding(&self, columns: usize) -> Result<(), HgError> {
        let mut previous = None;
        for &(index, coefficient) in &self.terms {
            if index >= columns {
                return Err(HgError::BadDivisor("relation column index is out of range"));
            }
            if coefficient == 0 {
                return Err(HgError::BadDivisor("relation coefficients must be nonzero"));
            }
            if previous.is_some_and(|prior| prior >= index) {
                return Err(HgError::BadDivisor(
                    "relation columns must be strictly increasing and unique",
                ));
            }
            previous = Some(index);
        }
        Ok(())
    }
}

/// The two independently recomputed sides of a relation and their equality.
/// `holds = false` records a valid verification attempt whose identity fails.
#[derive(Clone, Debug)]
pub struct RelationCertificate {
    pub holds: bool,
    pub lhs: Divisor,
    pub rhs: Divisor,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::highgenus::fp::Fe;

    fn field() -> Fp {
        Fp::new(101).unwrap()
    }

    fn odd_poly(genus: u32) -> Poly {
        // x^(2g+1)-x is squarefree at p=101 for every g in this module.
        let mut coefficients = vec![0u64; 2 * genus as usize + 2];
        coefficients[1] = 101 - 1;
        coefficients[2 * genus as usize + 1] = 1;
        Poly::from_coeffs(coefficients, &field())
    }

    fn even_poly(genus: u32) -> Poly {
        // x^(2g+2)-x, with square leading coefficient.
        let mut coefficients = vec![0u64; 2 * genus as usize + 3];
        coefficients[1] = 101 - 1;
        coefficients[2 * genus as usize + 2] = 1;
        Poly::from_coeffs(coefficients, &field())
    }

    fn nonbranch_point(model: &HyperellipticModel) -> (Fe, Fe) {
        let q = model.field().q_u64().unwrap();
        for i in 0..q {
            let x = model.field().element(i);
            let rhs = model.f().eval(x, model.field());
            if rhs.is_zero() {
                continue;
            }
            if let Some(y) = model.field().sqrt(rhs) {
                return (x, y);
            }
        }
        panic!("test curve has no nonbranch affine point");
    }

    #[test]
    fn metadata_covers_every_tag_without_overclaiming() {
        for (offset, tag) in GenusTag::ALL.into_iter().enumerate() {
            let genus = offset as u32 + 2;
            assert_eq!(tag.genus(), genus);
            assert_eq!(GenusTag::try_from(genus), Ok(tag));
            let metadata = tag.metadata();
            assert_eq!(metadata.geometric_weierstrass_points, 2 * genus + 2);
            assert_eq!(metadata.hyperelliptic_bielliptic_possible, genus <= 5);
            assert_eq!(metadata.trigonal, TrigonalStatus::HyperellipticGonalityTwo);
            assert!(!metadata.full_classification);
        }
        assert!(GenusTag::try_from(1).is_err());
        assert!(GenusTag::try_from(10).is_err());
    }

    #[test]
    fn odd_degree_models_and_weierstrass_counts_cover_genera_two_through_nine() {
        for tag in GenusTag::ALL {
            let model = HyperellipticModel::with_tag(field(), tag, odd_poly(tag.genus())).unwrap();
            assert_eq!(model.degree_model(), ModelDegree::Odd);
            assert!(model.odd_curve().is_some());
            let counted = model.weierstrass_points().unwrap();
            let count = counted.value;
            assert_eq!(count.geometric, 2 * tag.genus() + 2);
            assert_eq!(count.rational_at_infinity, 1);
            assert_eq!(count.rational_points_at_infinity, 1);
            assert_eq!(count.rational_total, count.rational_affine + 1);
            assert!(counted.costs.field_multiplications > 0);
        }

        // KAT: x^5-x over F_101 has x=0 and the four fourth roots of one
        // as affine branch points, plus infinity.
        let g2 = HyperellipticModel::odd_degree(field(), odd_poly(2)).unwrap();
        assert_eq!(g2.weierstrass_points().unwrap().value.rational_total, 6);
    }

    #[test]
    fn even_degree_models_distinguish_infinity_from_branch_points() {
        for tag in GenusTag::ALL {
            let model = HyperellipticModel::with_tag(field(), tag, even_poly(tag.genus())).unwrap();
            assert_eq!(model.degree_model(), ModelDegree::Even);
            assert!(model.odd_curve().is_none());
            let count = model.weierstrass_points().unwrap().value;
            assert_eq!(count.geometric, 2 * tag.genus() + 2);
            assert_eq!(count.rational_at_infinity, 0);
            assert_eq!(count.rational_points_at_infinity, 2);
            assert_eq!(count.rational_total, count.rational_affine);
        }

        // KAT: x^6-x has six affine roots over F_101 and two unramified
        // rational points at infinity.
        let g2 = HyperellipticModel::even_degree(field(), even_poly(2)).unwrap();
        let count = g2.weierstrass_points().unwrap().value;
        assert_eq!(count.rational_affine, 6);
        assert_eq!(count.rational_total, 6);

        // Leading coefficient 2 is a nonsquare modulo 101, so the two
        // geometric infinity points are not rational.
        let mut coefficients = vec![0u64; 7];
        coefficients[1] = 100;
        coefficients[6] = 2;
        let nonsquare_infinity =
            HyperellipticModel::even_degree(field(), Poly::from_coeffs(coefficients, &field()))
                .unwrap();
        assert_eq!(
            nonsquare_infinity
                .weierstrass_points()
                .unwrap()
                .value
                .rational_points_at_infinity,
            0
        );
    }

    #[test]
    fn mumford_and_cantor_known_answers_use_the_wrapped_engine() {
        let model = HyperellipticModel::odd_degree(field(), odd_poly(2)).unwrap();
        let branch = model.point_divisor(Fe::ZERO, Fe::ZERO).unwrap();
        model.validate_mumford(&branch).unwrap();
        assert_eq!(branch.u, Poly::x());
        assert!(branch.v.is_zero());

        let doubled = model.cantor_double(&branch).unwrap();
        assert!(doubled.value.is_identity());
        assert_eq!(doubled.costs.group_operations, 1);
        assert_eq!(model.cantor_neg(&branch).unwrap().value, branch);

        let (x, y) = nonbranch_point(&model);
        let point = model.point_divisor(x, y).unwrap();
        let negated = model.cantor_neg(&point).unwrap().value;
        let cancelled = model.cantor_add(&point, &negated).unwrap();
        assert!(cancelled.value.is_identity());
        assert!(cancelled.costs.group_operations > 0);
        assert_eq!(
            model
                .cantor_scalar_mul(&BigUint::from(1u32), &point)
                .unwrap()
                .value,
            point
        );

        let mut malformed = point.clone();
        malformed.u = Poly::zero();
        assert!(model.validate_mumford(&malformed).is_err());
    }

    #[test]
    fn arbitrary_target_certificate_replays_and_detects_tampering() {
        let model = HyperellipticModel::odd_degree(field(), odd_poly(2)).unwrap();
        let (x1, y1) = nonbranch_point(&model);
        let base = model.point_divisor(x1, y1).unwrap();
        // Deliberately choose an independent Weierstrass target, not k*base.
        let target = model.point_divisor(Fe::ZERO, Fe::ZERO).unwrap();
        let combined = model.cantor_add(&base, &target).unwrap().value;
        let relation = ArbitraryTargetRelation {
            terms: vec![(0, 1)],
            alpha: BigUint::from(1u32),
            beta: BigUint::from(1u32),
        };
        let verified = model
            .verify_arbitrary_target_relation(&[combined.clone()], &base, &target, &relation)
            .unwrap();
        assert!(verified.value.holds);
        assert_eq!(verified.value.lhs, combined);
        assert!(verified.costs.group_operations > 0);

        let tampered = ArbitraryTargetRelation {
            beta: BigUint::from(2u32),
            ..relation
        };
        let rejected = model
            .verify_arbitrary_target_relation(&[combined], &base, &target, &tampered)
            .unwrap();
        assert!(!rejected.value.holds);
        assert_ne!(rejected.value.lhs, rejected.value.rhs);

        let duplicate = ArbitraryTargetRelation {
            terms: vec![(0, 1), (0, -1)],
            alpha: BigUint::from(1u32),
            beta: BigUint::from(1u32),
        };
        assert!(model
            .verify_arbitrary_target_relation(&[base.clone()], &base, &target, &duplicate)
            .is_err());
    }

    #[test]
    fn even_model_checks_affine_pairs_but_reports_group_law_unsupported() {
        let model = HyperellipticModel::even_degree(field(), even_poly(2)).unwrap();
        let (x, y) = nonbranch_point(&model);
        let point = model.point_divisor(x, y).unwrap();
        model.validate_mumford(&point).unwrap();
        let error = model.cantor_add(&point, &point).unwrap_err();
        assert!(matches!(error, HgError::Unsupported(_)));
        assert!(model
            .verify_arbitrary_target_relation(
                &[point.clone()],
                &point,
                &point,
                &ArbitraryTargetRelation {
                    terms: vec![(0, 1)],
                    alpha: BigUint::from(1u32),
                    beta: BigUint::from(0u32),
                },
            )
            .is_err());
    }

    #[test]
    fn degree_genus_and_singularity_checks_reject_bad_models() {
        assert!(HyperellipticModel::new(field(), 1, odd_poly(1)).is_err());
        assert!(HyperellipticModel::new(field(), 3, odd_poly(2)).is_err());
        assert!(HyperellipticModel::new(field(), 2, even_poly(2)).is_ok());

        let repeated = Poly::from_coeffs(vec![0, 0, 1, 0, 0, 1], &field());
        assert!(HyperellipticModel::odd_degree(field(), repeated).is_err());

        let nonmonic_odd = odd_poly(2).mul_scalar(2u64, &field());
        assert!(HyperellipticModel::odd_degree(field(), nonmonic_odd).is_err());
    }
}
