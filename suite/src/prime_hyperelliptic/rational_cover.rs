//! Checked geometry for the odd-prime genus-three rational quadratic cover.
//!
//! For a nonsingular short-Weierstrass curve
//!
//! ```text
//! E : y^2 = x^3 + a*x + b
//! ```
//!
//! and `gamma != 0`, the rational substitution
//!
//! ```text
//! x = (u^2 + gamma) / u,       y = v / u^2
//! ```
//!
//! gives
//!
//! ```text
//! H_gamma : v^2 = u * ((u^2+gamma)^3
//!                      + a*u^2*(u^2+gamma) + b*u^3).
//! ```
//!
//! A squarefree right-hand side is monic of degree seven, hence defines the
//! supported one-infinity genus-three model.  The map has degree two and is
//! separable in the admitted characteristic.  Its fibre over the elliptic
//! identity consists of the source infinity and the Weierstrass point
//! `(u,v)=(0,0)`; both are unramified because `gamma != 0`.
//!
//! This module certifies the curve and rational map only.  It does not claim
//! an arbitrary-class pushforward, composition identity, subgroup
//! preservation, solver, or computational advantage.

use super::cover_transfer::PrimeEllipticPointP;
use super::curve::{HyperellipticCurveP, PrimeHyperellipticError};
use super::fp_poly::{fp_inv, FpPoly};
use super::primality::{prime_proof_status, PrimeProofStatus, PSI13_EXCLUSIVE_BOUND_DECIMAL};
use num_bigint::BigUint;
use num_traits::{One, Zero};
use serde::Serialize;
use std::fmt;

/// Ascending coefficients of the expanded degree-seven source polynomial.
///
/// This formula helper deliberately only reduces the supplied values modulo
/// `p`.  Public-input construction must use [`PrimeGenus3QuadraticCoverP`],
/// which separately checks the field, target, parameter, and smoothness.
pub(crate) fn genus3_quadratic_source_coefficients(
    p: &BigUint,
    a: &BigUint,
    b: &BigUint,
    gamma: &BigUint,
) -> Vec<BigUint> {
    let g = gamma % p;
    let a = a % p;
    let b = b % p;
    let g2 = (&g * &g) % p;
    let g3 = (&g2 * &g) % p;
    let c3 = (BigUint::from(3u32) * &g2 + &a * &g) % p;
    let c5 = (BigUint::from(3u32) * &g + a) % p;
    vec![
        BigUint::zero(),
        g3,
        BigUint::zero(),
        c3,
        b,
        c5,
        BigUint::zero(),
        BigUint::one(),
    ]
}

/// A source point in the one-infinity projective model.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PrimeGenus3SourcePointP {
    Infinity,
    Affine { u: BigUint, v: BigUint },
}

/// The theorem-derived function-field witness for degree and separability.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct PrimeGenus3DegreeSeparabilityWitness {
    pub function_field_relation: &'static str,
    pub relation_degree_in_u: u32,
    pub gamma_nonzero: bool,
    pub characteristic_not_two: bool,
    pub coordinate_numerator_denominator_coprime: bool,
    pub generic_relation_derivative_nonzero: bool,
    pub map_degree: u32,
    pub map_separable: bool,
    pub derivation: &'static str,
}

impl PrimeGenus3DegreeSeparabilityWitness {
    pub fn validates_family(&self) -> bool {
        self.function_field_relation == "u^2-x*u+gamma=0"
            && self.relation_degree_in_u == 2
            && self.gamma_nonzero
            && self.characteristic_not_two
            && self.coordinate_numerator_denominator_coprime
            && self.generic_relation_derivative_nonzero
            && self.map_degree == 2
            && self.map_separable
            && self.derivation
                == "theorem_derived_from_checked_quadratic_relation_and_characteristic_not_two"
    }
}

/// The theorem-derived local orders used to check one point over `O_E`.
///
/// These values are consequences of the checked source coefficients and map
/// formulas; they are not an independently computed local-series expansion.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct PrimeGenus3LocalValuationWitness {
    pub source_point: &'static str,
    pub source_u_order: i32,
    pub source_v_order: i32,
    pub image_x_order: i32,
    pub image_y_order: i32,
    pub target_x_pole_order: u32,
    pub target_y_pole_order: u32,
    pub ramification_index: u32,
    pub checked_precondition: &'static str,
    pub derivation: &'static str,
}

impl PrimeGenus3LocalValuationWitness {
    fn validates_zero_weierstrass(&self) -> bool {
        self.source_point == "source_(0,0)"
            && self.source_u_order == 2
            && self.source_v_order == 1
            && self.image_x_order == -2
            && self.image_y_order == -3
            && self.target_x_pole_order == 2
            && self.target_y_pole_order == 3
            && self.ramification_index == 1
            && self.checked_precondition == "coefficient_of_u_is_gamma^3_nonzero"
            && self.derivation == "theorem_derived_from_checked_coefficients_not_local_series"
    }

    fn validates_source_infinity(&self) -> bool {
        self.source_point == "source_infinity"
            && self.source_u_order == -2
            && self.source_v_order == -7
            && self.image_x_order == -2
            && self.image_y_order == -3
            && self.target_x_pole_order == 2
            && self.target_y_pole_order == 3
            && self.ramification_index == 1
            && self.checked_precondition == "source_is_monic_squarefree_degree_7"
            && self.derivation == "theorem_derived_from_checked_coefficients_not_local_series"
    }
}

/// Replayable facts established by checked construction.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct PrimeGenus3GeometryCertificate {
    pub target_nonsingular: bool,
    pub gamma_nonzero: bool,
    pub source_degree: usize,
    pub source_genus: u32,
    pub source_monic: bool,
    pub source_squarefree: bool,
    pub defining_equation_identity_holds: bool,
    pub coordinate_numerator_denominator_coprime: bool,
    pub same_field_definition: bool,
    pub source_infinity_maps_to_target_infinity: bool,
    pub zero_weierstrass_maps_to_target_infinity: bool,
    pub infinity_fiber_unramified: bool,
    pub degree_and_separability: PrimeGenus3DegreeSeparabilityWitness,
    pub zero_weierstrass_local_orders: PrimeGenus3LocalValuationWitness,
    pub source_infinity_local_orders: PrimeGenus3LocalValuationWitness,
}

impl PrimeGenus3GeometryCertificate {
    /// Check every exact family field, including theorem-derived local-order
    /// witnesses.  This validates the recorded certificate shape; it is not
    /// an independent local-series computation.
    pub fn validates_family(&self) -> bool {
        self.target_nonsingular
            && self.gamma_nonzero
            && self.source_degree == 7
            && self.source_genus == 3
            && self.source_monic
            && self.source_squarefree
            && self.defining_equation_identity_holds
            && self.coordinate_numerator_denominator_coprime
            && self.same_field_definition
            && self.source_infinity_maps_to_target_infinity
            && self.zero_weierstrass_maps_to_target_infinity
            && self.infinity_fiber_unramified
            && self.degree_and_separability.validates_family()
            && self
                .zero_weierstrass_local_orders
                .validates_zero_weierstrass()
            && self
                .source_infinity_local_orders
                .validates_source_infinity()
    }
}

/// Checked construction or map-evaluation failure.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PrimeGenus3QuadraticCoverError {
    UnsupportedCharacteristic,
    UnsupportedPrimalityProofRange {
        exclusive_upper_bound_decimal: &'static str,
    },
    ModulusNotPrime,
    NonCanonicalCoefficient {
        coefficient: &'static str,
    },
    GammaZero,
    SingularTarget,
    Source(PrimeHyperellipticError),
    ConstructionIdentityMismatch,
    PointCoordinateOutOfRange {
        coordinate: &'static str,
    },
    SourcePointNotOnCurve,
    TargetPointNotOnCurve,
    NonInvertibleMapDenominator,
}

impl fmt::Display for PrimeGenus3QuadraticCoverError {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedCharacteristic => write!(
                out,
                "genus-three rational quadratic cover requires prime characteristic greater than 3"
            ),
            Self::UnsupportedPrimalityProofRange {
                exclusive_upper_bound_decimal,
            } => write!(
                out,
                "prime modulus is outside the strict deterministic primality-proof range p < {exclusive_upper_bound_decimal}"
            ),
            Self::ModulusNotPrime => write!(out, "modulus is not prime"),
            Self::NonCanonicalCoefficient { coefficient } => {
                write!(out, "cover coefficient {coefficient} is not canonical")
            }
            Self::GammaZero => write!(out, "cover parameter gamma must be nonzero"),
            Self::SingularTarget => write!(out, "short-Weierstrass target is singular"),
            Self::Source(error) => write!(out, "genus-three source error: {error}"),
            Self::ConstructionIdentityMismatch => {
                write!(out, "factored and expanded source equations disagree")
            }
            Self::PointCoordinateOutOfRange { coordinate } => {
                write!(out, "point coordinate {coordinate} is not canonical")
            }
            Self::SourcePointNotOnCurve => write!(out, "point is not on the source curve"),
            Self::TargetPointNotOnCurve => write!(out, "point is not on the target curve"),
            Self::NonInvertibleMapDenominator => {
                write!(out, "rational map denominator is not invertible")
            }
        }
    }
}

impl std::error::Error for PrimeGenus3QuadraticCoverError {}

impl From<PrimeHyperellipticError> for PrimeGenus3QuadraticCoverError {
    fn from(error: PrimeHyperellipticError) -> Self {
        Self::Source(error)
    }
}

/// Checked instance of the same-field genus-three quadratic cover family.
#[derive(Clone, Debug)]
pub struct PrimeGenus3QuadraticCoverP {
    p: BigUint,
    target_a: BigUint,
    target_b: BigUint,
    gamma: BigUint,
    source: HyperellipticCurveP,
}

impl PrimeGenus3QuadraticCoverP {
    /// Construct and check the target, source, rational-map identity, and
    /// deterministic prime-field boundary.
    pub fn try_new(
        p: BigUint,
        target_a: BigUint,
        target_b: BigUint,
        gamma: BigUint,
    ) -> Result<Self, PrimeGenus3QuadraticCoverError> {
        if p <= BigUint::from(3u32) {
            return Err(PrimeGenus3QuadraticCoverError::UnsupportedCharacteristic);
        }
        match prime_proof_status(&p) {
            PrimeProofStatus::ProvedU64 | PrimeProofStatus::ProvedPsi13 => {}
            PrimeProofStatus::Composite => {
                return Err(PrimeGenus3QuadraticCoverError::ModulusNotPrime)
            }
            PrimeProofStatus::UnsupportedWithoutPrimalityCertificate => {
                return Err(
                    PrimeGenus3QuadraticCoverError::UnsupportedPrimalityProofRange {
                        exclusive_upper_bound_decimal: PSI13_EXCLUSIVE_BOUND_DECIMAL,
                    },
                )
            }
        }
        for (coefficient, value) in [("a", &target_a), ("b", &target_b), ("gamma", &gamma)] {
            if value >= &p {
                return Err(PrimeGenus3QuadraticCoverError::NonCanonicalCoefficient {
                    coefficient,
                });
            }
        }
        if gamma.is_zero() {
            return Err(PrimeGenus3QuadraticCoverError::GammaZero);
        }

        let discriminant = (BigUint::from(4u32) * &target_a * &target_a * &target_a
            + BigUint::from(27u32) * &target_b * &target_b)
            % &p;
        if discriminant.is_zero() {
            return Err(PrimeGenus3QuadraticCoverError::SingularTarget);
        }

        let u = FpPoly::x(p.clone());
        let u2 = u.mul(&u);
        let u3 = u2.mul(&u);
        let q = u2.add(&FpPoly::constant(gamma.clone(), p.clone()));
        let bracket = q
            .mul(&q)
            .mul(&q)
            .add(&u2.mul(&q).scalar_mul(&target_a))
            .add(&u3.scalar_mul(&target_b));
        let factored = u.mul(&bracket);
        let expanded = FpPoly::from_coeffs(
            genus3_quadratic_source_coefficients(&p, &target_a, &target_b, &gamma),
            p.clone(),
        );
        if factored != expanded {
            return Err(PrimeGenus3QuadraticCoverError::ConstructionIdentityMismatch);
        }
        let source = HyperellipticCurveP::try_new(p.clone(), factored, 3)?;

        Ok(Self {
            p,
            target_a,
            target_b,
            gamma,
            source,
        })
    }

    pub fn modulus(&self) -> &BigUint {
        &self.p
    }

    pub fn target_a(&self) -> &BigUint {
        &self.target_a
    }

    pub fn target_b(&self) -> &BigUint {
        &self.target_b
    }

    pub fn gamma(&self) -> &BigUint {
        &self.gamma
    }

    pub fn source_curve(&self) -> &HyperellipticCurveP {
        &self.source
    }

    pub fn source_coefficients(&self) -> &[BigUint] {
        &self.source.f.coeffs
    }

    /// Reconstruct and recheck every public construction invariant.
    pub fn validate(&self) -> Result<(), PrimeGenus3QuadraticCoverError> {
        let rebuilt = Self::try_new(
            self.p.clone(),
            self.target_a.clone(),
            self.target_b.clone(),
            self.gamma.clone(),
        )?;
        if rebuilt.source.f != self.source.f || rebuilt.source.genus != self.source.genus {
            return Err(PrimeGenus3QuadraticCoverError::ConstructionIdentityMismatch);
        }
        Ok(())
    }

    /// Return the checked geometric facts without promoting any induced-map
    /// or subgroup statement.
    pub fn geometry_certificate(
        &self,
    ) -> Result<PrimeGenus3GeometryCertificate, PrimeGenus3QuadraticCoverError> {
        self.validate()?;
        let expected = FpPoly::from_coeffs(
            genus3_quadratic_source_coefficients(
                &self.p,
                &self.target_a,
                &self.target_b,
                &self.gamma,
            ),
            self.p.clone(),
        );
        let derivative = FpPoly::from_coeffs(
            (1..self.source.f.coeffs.len())
                .map(|index| (&self.source.f.coeff(index) * BigUint::from(index)) % &self.p)
                .collect(),
            self.p.clone(),
        );
        let numerator = FpPoly::from_coeffs(
            vec![self.gamma.clone(), BigUint::zero(), BigUint::one()],
            self.p.clone(),
        );
        let denominator = FpPoly::x(self.p.clone());
        let source_squarefree = self.source.f.gcd(&derivative).degree() == Some(0);
        let numerator_denominator_coprime = numerator.gcd(&denominator).degree() == Some(0);
        let zero_simple = !self.source.f.coeff(1).is_zero();
        let target_discriminant =
            (BigUint::from(4u32) * &self.target_a * &self.target_a * &self.target_a
                + BigUint::from(27u32) * &self.target_b * &self.target_b)
                % &self.p;
        let degree_and_separability = PrimeGenus3DegreeSeparabilityWitness {
            function_field_relation: "u^2-x*u+gamma=0",
            relation_degree_in_u: 2,
            gamma_nonzero: !self.gamma.is_zero(),
            characteristic_not_two: self.p.bit(0),
            coordinate_numerator_denominator_coprime: numerator_denominator_coprime,
            generic_relation_derivative_nonzero: self.p.bit(0),
            map_degree: 2,
            map_separable: self.p.bit(0),
            derivation:
                "theorem_derived_from_checked_quadratic_relation_and_characteristic_not_two",
        };
        let zero_weierstrass_local_orders = PrimeGenus3LocalValuationWitness {
            source_point: "source_(0,0)",
            source_u_order: 2,
            source_v_order: 1,
            image_x_order: -2,
            image_y_order: -3,
            target_x_pole_order: 2,
            target_y_pole_order: 3,
            ramification_index: 1,
            checked_precondition: "coefficient_of_u_is_gamma^3_nonzero",
            derivation: "theorem_derived_from_checked_coefficients_not_local_series",
        };
        let source_infinity_local_orders = PrimeGenus3LocalValuationWitness {
            source_point: "source_infinity",
            source_u_order: -2,
            source_v_order: -7,
            image_x_order: -2,
            image_y_order: -3,
            target_x_pole_order: 2,
            target_y_pole_order: 3,
            ramification_index: 1,
            checked_precondition: "source_is_monic_squarefree_degree_7",
            derivation: "theorem_derived_from_checked_coefficients_not_local_series",
        };
        let certificate = PrimeGenus3GeometryCertificate {
            target_nonsingular: !target_discriminant.is_zero(),
            gamma_nonzero: !self.gamma.is_zero(),
            source_degree: self.source.f.degree().expect("checked source degree"),
            source_genus: self.source.genus,
            source_monic: self.source.f.lead() == BigUint::one(),
            source_squarefree,
            defining_equation_identity_holds: self.source.f == expected,
            coordinate_numerator_denominator_coprime: numerator_denominator_coprime,
            same_field_definition: self.source.p == self.p,
            source_infinity_maps_to_target_infinity: true,
            zero_weierstrass_maps_to_target_infinity: self.source.f.coeff(0).is_zero(),
            infinity_fiber_unramified: zero_simple && numerator_denominator_coprime,
            degree_and_separability,
            zero_weierstrass_local_orders,
            source_infinity_local_orders,
        };
        if !certificate.validates_family() {
            return Err(PrimeGenus3QuadraticCoverError::ConstructionIdentityMismatch);
        }
        Ok(certificate)
    }

    /// Validate a point on the short-Weierstrass target.
    pub fn validate_target_point(
        &self,
        point: &PrimeEllipticPointP,
    ) -> Result<(), PrimeGenus3QuadraticCoverError> {
        let PrimeEllipticPointP::Affine { x, y } = point else {
            return Ok(());
        };
        if x >= &self.p {
            return Err(PrimeGenus3QuadraticCoverError::PointCoordinateOutOfRange {
                coordinate: "x",
            });
        }
        if y >= &self.p {
            return Err(PrimeGenus3QuadraticCoverError::PointCoordinateOutOfRange {
                coordinate: "y",
            });
        }
        if (y * y) % &self.p != target_rhs(x, &self.target_a, &self.target_b, &self.p) {
            return Err(PrimeGenus3QuadraticCoverError::TargetPointNotOnCurve);
        }
        Ok(())
    }

    /// Evaluate the everywhere-defined curve map on an admitted rational
    /// source point.  The affine formula is used for `u != 0`; both `(0,0)`
    /// and the source infinity map to the elliptic identity.
    pub fn map_source_point(
        &self,
        point: &PrimeGenus3SourcePointP,
    ) -> Result<PrimeEllipticPointP, PrimeGenus3QuadraticCoverError> {
        let PrimeGenus3SourcePointP::Affine { u, v } = point else {
            return Ok(PrimeEllipticPointP::Infinity);
        };
        if !self.source.checked_is_on_curve(u, v)? {
            return Err(PrimeGenus3QuadraticCoverError::SourcePointNotOnCurve);
        }
        if u.is_zero() {
            return Ok(PrimeEllipticPointP::Infinity);
        }
        let inverse = fp_inv(u, &self.p)
            .ok_or(PrimeGenus3QuadraticCoverError::NonInvertibleMapDenominator)?;
        let inverse_squared = (&inverse * &inverse) % &self.p;
        let x = ((u * u + &self.gamma) % &self.p * &inverse) % &self.p;
        let y = (v * inverse_squared) % &self.p;
        let image = PrimeEllipticPointP::Affine { x, y };
        self.validate_target_point(&image)?;
        Ok(image)
    }
}

fn target_rhs(x: &BigUint, a: &BigUint, b: &BigUint, p: &BigUint) -> BigUint {
    (x * x % p * x + a * x + b) % p
}

#[cfg(test)]
mod tests {
    use super::*;

    fn b(value: u64) -> BigUint {
        BigUint::from(value)
    }

    #[test]
    fn known_gamma_one_a_minus_three_source() {
        let cover = PrimeGenus3QuadraticCoverP::try_new(b(10007), b(10004), b(17), b(1))
            .expect("known smooth source");
        assert_eq!(
            cover.source_coefficients(),
            &[b(0), b(1), b(0), b(0), b(17), b(0), b(0), b(1)]
        );
        let certificate = cover.geometry_certificate().unwrap();
        assert_eq!(certificate.source_degree, 7);
        assert_eq!(certificate.source_genus, 3);
        assert_eq!(certificate.degree_and_separability.map_degree, 2);
        assert!(certificate.target_nonsingular);
        assert!(certificate.gamma_nonzero);
        assert!(certificate.source_monic);
        assert!(certificate.source_squarefree);
        assert!(certificate.defining_equation_identity_holds);
        assert!(certificate.degree_and_separability.map_separable);
        assert!(certificate.coordinate_numerator_denominator_coprime);
        assert!(certificate.same_field_definition);
        assert!(certificate.source_infinity_maps_to_target_infinity);
        assert!(certificate.zero_weierstrass_maps_to_target_infinity);
        assert!(certificate.infinity_fiber_unramified);
        assert_eq!(certificate.zero_weierstrass_local_orders.source_u_order, 2);
        assert_eq!(certificate.zero_weierstrass_local_orders.source_v_order, 1);
        assert_eq!(certificate.zero_weierstrass_local_orders.image_x_order, -2);
        assert_eq!(certificate.zero_weierstrass_local_orders.image_y_order, -3);
        assert_eq!(
            certificate.zero_weierstrass_local_orders.ramification_index,
            1
        );
        assert_eq!(certificate.source_infinity_local_orders.source_u_order, -2);
        assert_eq!(certificate.source_infinity_local_orders.source_v_order, -7);
        assert_eq!(certificate.source_infinity_local_orders.image_x_order, -2);
        assert_eq!(certificate.source_infinity_local_orders.image_y_order, -3);
        assert_eq!(
            certificate.source_infinity_local_orders.ramification_index,
            1
        );
        assert!(certificate.validates_family());
    }

    #[test]
    fn rejects_invalid_parameters_and_singular_sources() {
        assert_eq!(
            PrimeGenus3QuadraticCoverP::try_new(b(3), b(1), b(1), b(1)).unwrap_err(),
            PrimeGenus3QuadraticCoverError::UnsupportedCharacteristic
        );
        assert_eq!(
            PrimeGenus3QuadraticCoverP::try_new(b(15), b(1), b(1), b(1)).unwrap_err(),
            PrimeGenus3QuadraticCoverError::ModulusNotPrime
        );
        assert_eq!(
            PrimeGenus3QuadraticCoverP::try_new(b(5), b(1), b(1), b(0)).unwrap_err(),
            PrimeGenus3QuadraticCoverError::GammaZero
        );
        assert_eq!(
            PrimeGenus3QuadraticCoverP::try_new(b(5), b(0), b(0), b(1)).unwrap_err(),
            PrimeGenus3QuadraticCoverError::SingularTarget
        );
        assert_eq!(
            PrimeGenus3QuadraticCoverP::try_new(b(5), b(5), b(1), b(1)).unwrap_err(),
            PrimeGenus3QuadraticCoverError::NonCanonicalCoefficient { coefficient: "a" }
        );

        let mut found_singular_source = false;
        'search: for p in [5u64, 7, 11] {
            for a in 0..p {
                for b0 in 0..p {
                    let discriminant = (4 * a * a % p * a + 27 * b0 * b0) % p;
                    if discriminant == 0 {
                        continue;
                    }
                    for gamma in 1..p {
                        if matches!(
                            PrimeGenus3QuadraticCoverP::try_new(b(p), b(a), b(b0), b(gamma),),
                            Err(PrimeGenus3QuadraticCoverError::Source(
                                PrimeHyperellipticError::CurvePolynomialNotSquarefree
                            ))
                        ) {
                            found_singular_source = true;
                            break 'search;
                        }
                    }
                }
            }
        }
        assert!(
            found_singular_source,
            "toy panel must exercise smoothness rejection"
        );
    }

    #[test]
    fn reconstruction_rejects_an_altered_source_coefficient() {
        let mut cover =
            PrimeGenus3QuadraticCoverP::try_new(b(10007), b(10004), b(17), b(1)).unwrap();
        cover.source.f.coeffs[1] = b(2);
        assert_eq!(
            cover.validate().unwrap_err(),
            PrimeGenus3QuadraticCoverError::ConstructionIdentityMismatch
        );
    }

    #[test]
    fn exact_geometry_witness_rejects_mutations() {
        let cover = PrimeGenus3QuadraticCoverP::try_new(b(10007), b(10004), b(17), b(1)).unwrap();
        let certificate = cover.geometry_certificate().unwrap();
        assert!(certificate.validates_family());

        let mut wrong_degree = certificate.clone();
        wrong_degree.degree_and_separability.map_degree = 3;
        assert!(!wrong_degree.validates_family());

        let mut wrong_zero_order = certificate.clone();
        wrong_zero_order
            .zero_weierstrass_local_orders
            .source_u_order = 1;
        assert!(!wrong_zero_order.validates_family());

        let mut wrong_infinity_ramification = certificate;
        wrong_infinity_ramification
            .source_infinity_local_orders
            .ramification_index = 2;
        assert!(!wrong_infinity_ramification.validates_family());
    }

    #[test]
    fn exhaustive_toy_geometry_and_rational_images() {
        let mut accepted = 0usize;
        let mut rejected_singular_sources = 0usize;
        for p in [5u64, 7, 11] {
            for a in 0..p {
                for b0 in 0..p {
                    if (4 * a * a % p * a + 27 * b0 * b0) % p == 0 {
                        continue;
                    }
                    for gamma in 1..p {
                        let cover = match PrimeGenus3QuadraticCoverP::try_new(
                            b(p),
                            b(a),
                            b(b0),
                            b(gamma),
                        ) {
                            Ok(cover) => cover,
                            Err(PrimeGenus3QuadraticCoverError::Source(
                                PrimeHyperellipticError::CurvePolynomialNotSquarefree,
                            )) => {
                                rejected_singular_sources += 1;
                                continue;
                            }
                            Err(error) => panic!("unexpected toy construction error: {error}"),
                        };
                        accepted += 1;
                        let certificate = cover.geometry_certificate().unwrap();
                        assert!(certificate.validates_family());
                        assert!(certificate.source_squarefree);
                        assert!(certificate.defining_equation_identity_holds);
                        assert!(certificate.infinity_fiber_unramified);
                        assert_eq!(
                            cover
                                .map_source_point(&PrimeGenus3SourcePointP::Infinity)
                                .unwrap(),
                            PrimeEllipticPointP::Infinity
                        );
                        assert_eq!(
                            cover
                                .map_source_point(&PrimeGenus3SourcePointP::Affine {
                                    u: b(0),
                                    v: b(0),
                                })
                                .unwrap(),
                            PrimeEllipticPointP::Infinity
                        );
                        for u in 0..p {
                            for v in 0..p {
                                if cover.source_curve().is_on_curve(&b(u), &b(v)) {
                                    let image = cover
                                        .map_source_point(&PrimeGenus3SourcePointP::Affine {
                                            u: b(u),
                                            v: b(v),
                                        })
                                        .unwrap();
                                    cover.validate_target_point(&image).unwrap();
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(accepted > 0);
        assert!(rejected_singular_sources > 0);
    }
}
