//! Checked degree-one changes of target model for odd-prime transfers.
//!
//! The quadratic-cover backend works on a short-Weierstrass target
//!
//! ```text
//! E_s : Y^2 = X^3 + a*X + b.
//! ```
//!
//! This module supplies the exact projective isomorphism to a Montgomery
//! model
//!
//! ```text
//! E_m : B*y^2 = x^3 + A*x^2 + x
//! ```
//!
//! in characteristic greater than three.  With `s=A/3`,
//!
//! ```text
//! a = (1 - A^2/3)/B^2,       b = (2*s^3 - s)/B^3,
//! x = B*X - s,                y = B*Y.
//! ```
//!
//! On the smooth plane cubics the maps are defined everywhere:
//!
//! ```text
//! [X:Y:Z] -> [B*X-s*Z : B*Y : Z]
//! [x:y:z] -> [x+s*z : y : B*z].
//! ```
//!
//! Their compositions multiply every homogeneous coordinate by the nonzero
//! scalar `B`, and the unique point at infinity `[0:1:0]` is therefore
//! retained.
//!
//! The module also supplies a separate typed completion for twisted and
//! scaled Edwards targets.  It uses the four-coordinate graph closure
//!
//! ```text
//! a*X^2 + Y^2 = Z^2 + d*T^2,       X*Y = Z*T
//! X^2 + Y^2 = c^2*(Z^2+d*T^2),     X*Y = Z*T,
//! ```
//!
//! respectively.  This retains the identity, rational two-torsion, and both
//! `Z=0` boundary charts instead of silently dropping the exceptional points
//! of an affine birational formula.  The resulting Edwards/Montgomery change
//! is a degree-one coordinate isomorphism; it is not a curve cover and does
//! not by itself certify a subgroup transfer.
//!
//! Construction uses the same deterministic prime-proof boundary as the
//! checked quadratic-cover backend.  A catalog normalization whose modulus
//! lies outside that boundary remains unsupported until it carries an
//! accepted primality certificate; an algebraic coordinate identity alone is
//! not field or subgroup evidence.

use super::cover_transfer::PrimeEllipticPointP;
use super::fp_poly::fp_inv;
use super::primality::{prime_proof_status, PrimeProofStatus, PSI13_EXCLUSIVE_BOUND_DECIMAL};
use num_bigint::BigUint;
use num_traits::{One, Zero};
use std::fmt;

/// An affine point or the identity on `B*y^2=x^3+A*x^2+x`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PrimeMontgomeryPointP {
    Infinity,
    Affine { x: BigUint, y: BigUint },
}

/// A coordinate-bounded homogeneous triple on one of the two plane-cubic models.
///
/// The all-zero triple is never a point.  Equivalent nonzero scalar multiples
/// represent the same projective point; map round trips consequently need not
/// return the byte-identical triple.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PrimeProjectivePointP {
    pub x: BigUint,
    pub y: BigUint,
    pub z: BigUint,
}

/// The two Edwards target models admitted by the checked projective adapter.
///
/// Coefficients are required to be canonical representatives in `F_p`.
/// `Twisted` represents `a*x^2+y^2=1+d*x^2*y^2`; `Scaled` represents
/// `x^2+y^2=c^2*(1+d*x^2*y^2)`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PrimeEdwardsModelP {
    Twisted { a: BigUint, d: BigUint },
    Scaled { c: BigUint, d: BigUint },
}

/// A coordinate-bounded point on the four-coordinate Edwards graph closure.
///
/// Equivalent nonzero common scalar multiples represent the same point.  The
/// `T` coordinate is part of the representation: checking only the plane
/// quartic and reconstructing `T` would lose one or both boundary charts.
/// The derived `PartialEq`/`Eq` compares raw representatives only; callers
/// comparing curve points must use [`PrimeEdwardsAdapterP::projectively_equal`]
/// or canonicalize both representatives first.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PrimeEdwardsProjectivePointP {
    pub x: BigUint,
    pub y: BigUint,
    pub z: BigUint,
    pub t: BigUint,
}

/// Checked failure while constructing or applying an Edwards model map.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PrimeEdwardsAdapterError {
    Montgomery(PrimeMontgomeryAdapterError),
    NonCanonicalCoefficient { coefficient: &'static str },
    SingularEdwardsModel,
    CoefficientIdentityMismatch,
    PointCoordinateOutOfRange { coordinate: &'static str },
    InvalidProjectivePoint,
    PointNotOnEdwardsModel,
    ProjectivePointNotAffine,
    ProjectiveRoundTripMismatch { direction: &'static str },
}

impl fmt::Display for PrimeEdwardsAdapterError {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Montgomery(error) => write!(out, "Montgomery target adapter error: {error}"),
            Self::NonCanonicalCoefficient { coefficient } => {
                write!(out, "Edwards coefficient {coefficient} is not canonical")
            }
            Self::SingularEdwardsModel => write!(
                out,
                "Edwards model requires nonzero parameters and distinct effective a,d"
            ),
            Self::CoefficientIdentityMismatch => {
                write!(out, "Edwards/Montgomery coefficient identity failed")
            }
            Self::PointCoordinateOutOfRange { coordinate } => {
                write!(out, "point coordinate {coordinate} is not canonical")
            }
            Self::InvalidProjectivePoint => {
                write!(out, "the all-zero Edwards projective tuple is invalid")
            }
            Self::PointNotOnEdwardsModel => {
                write!(out, "point is not on the selected Edwards model")
            }
            Self::ProjectivePointNotAffine => {
                write!(
                    out,
                    "Edwards projective point is outside the Z != 0 affine chart"
                )
            }
            Self::ProjectiveRoundTripMismatch { direction } => {
                write!(out, "projective Edwards round trip failed: {direction}")
            }
        }
    }
}

impl std::error::Error for PrimeEdwardsAdapterError {}

impl From<PrimeMontgomeryAdapterError> for PrimeEdwardsAdapterError {
    fn from(error: PrimeMontgomeryAdapterError) -> Self {
        Self::Montgomery(error)
    }
}

/// Checked failure while constructing or applying a Montgomery model map.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PrimeMontgomeryAdapterError {
    UnsupportedCharacteristic,
    UnsupportedPrimalityProofRange {
        exclusive_upper_bound_decimal: &'static str,
    },
    ModulusNotPrime,
    NonCanonicalCoefficient {
        coefficient: &'static str,
    },
    SingularMontgomeryModel,
    CoefficientIdentityMismatch,
    PointCoordinateOutOfRange {
        coordinate: &'static str,
    },
    InvalidProjectivePoint,
    PointNotOnShortModel,
    PointNotOnMontgomeryModel,
}

impl fmt::Display for PrimeMontgomeryAdapterError {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedCharacteristic => write!(
                out,
                "Montgomery target normalization requires prime characteristic greater than 3"
            ),
            Self::UnsupportedPrimalityProofRange {
                exclusive_upper_bound_decimal,
            } => write!(
                out,
                "prime modulus is outside the strict deterministic primality-proof range p < {exclusive_upper_bound_decimal}"
            ),
            Self::ModulusNotPrime => write!(out, "modulus is not prime"),
            Self::NonCanonicalCoefficient { coefficient } => {
                write!(out, "Montgomery coefficient {coefficient} is not canonical")
            }
            Self::SingularMontgomeryModel => {
                write!(out, "Montgomery model requires B*(A^2-4) != 0")
            }
            Self::CoefficientIdentityMismatch => {
                write!(out, "Montgomery/short-Weierstrass coefficient identity failed")
            }
            Self::PointCoordinateOutOfRange { coordinate } => {
                write!(out, "point coordinate {coordinate} is not canonical")
            }
            Self::InvalidProjectivePoint => write!(out, "the all-zero projective triple is invalid"),
            Self::PointNotOnShortModel => {
                write!(out, "point is not on the short-Weierstrass model")
            }
            Self::PointNotOnMontgomeryModel => {
                write!(out, "point is not on the Montgomery model")
            }
        }
    }
}

impl std::error::Error for PrimeMontgomeryAdapterError {}

/// A checked projective isomorphism from a short-Weierstrass curve to a
/// Montgomery curve over the same prime field.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PrimeMontgomeryAdapterP {
    p: BigUint,
    montgomery_a: BigUint,
    montgomery_b: BigUint,
    shift_a_over_3: BigUint,
    inverse_b: BigUint,
    short_a: BigUint,
    short_b: BigUint,
}

impl PrimeMontgomeryAdapterP {
    /// Construct the exact map and recheck its coefficient identities.
    pub fn try_new(
        p: BigUint,
        montgomery_a: BigUint,
        montgomery_b: BigUint,
    ) -> Result<Self, PrimeMontgomeryAdapterError> {
        if p <= BigUint::from(3u32) {
            return Err(PrimeMontgomeryAdapterError::UnsupportedCharacteristic);
        }
        match prime_proof_status(&p) {
            PrimeProofStatus::ProvedU64 | PrimeProofStatus::ProvedPsi13 => {}
            PrimeProofStatus::Composite => {
                return Err(PrimeMontgomeryAdapterError::ModulusNotPrime)
            }
            PrimeProofStatus::UnsupportedWithoutPrimalityCertificate => {
                return Err(
                    PrimeMontgomeryAdapterError::UnsupportedPrimalityProofRange {
                        exclusive_upper_bound_decimal: PSI13_EXCLUSIVE_BOUND_DECIMAL,
                    },
                )
            }
        }
        for (coefficient, value) in [("A", &montgomery_a), ("B", &montgomery_b)] {
            if value >= &p {
                return Err(PrimeMontgomeryAdapterError::NonCanonicalCoefficient { coefficient });
            }
        }
        let four = BigUint::from(4u32) % &p;
        if montgomery_b.is_zero() || mod_square(&montgomery_a, &p) == four {
            return Err(PrimeMontgomeryAdapterError::SingularMontgomeryModel);
        }

        // p > 3 is prime and B != 0, so these inverses exist.
        let inverse_3 = fp_inv(&BigUint::from(3u32), &p)
            .ok_or(PrimeMontgomeryAdapterError::CoefficientIdentityMismatch)?;
        let inverse_b = fp_inv(&montgomery_b, &p)
            .ok_or(PrimeMontgomeryAdapterError::CoefficientIdentityMismatch)?;
        let shift_a_over_3 = mod_mul(&montgomery_a, &inverse_3, &p);
        let inverse_b_squared = mod_square(&inverse_b, &p);
        let inverse_b_cubed = mod_mul(&inverse_b_squared, &inverse_b, &p);
        let a_squared_over_3 = mod_mul(&mod_square(&montgomery_a, &p), &inverse_3, &p);
        let short_a = mod_mul(
            &mod_sub(&BigUint::one(), &a_squared_over_3, &p),
            &inverse_b_squared,
            &p,
        );
        let two_shift_cubed = mod_mul(
            &BigUint::from(2u32),
            &mod_mul(&mod_square(&shift_a_over_3, &p), &shift_a_over_3, &p),
            &p,
        );
        let short_b = mod_mul(
            &mod_sub(&two_shift_cubed, &shift_a_over_3, &p),
            &inverse_b_cubed,
            &p,
        );

        // Recheck the exact identities in the direction stored by the cover
        // catalog instead of trusting the derivation above.
        let b_squared = mod_square(&montgomery_b, &p);
        let b_cubed = mod_mul(&b_squared, &montgomery_b, &p);
        if mod_add(&mod_mul(&short_a, &b_squared, &p), &a_squared_over_3, &p) != BigUint::one()
            || mod_add(&mod_mul(&short_b, &b_cubed, &p), &shift_a_over_3, &p) != two_shift_cubed
        {
            return Err(PrimeMontgomeryAdapterError::CoefficientIdentityMismatch);
        }
        let short_discriminant = mod_add(
            &mod_mul(
                &BigUint::from(4u32),
                &mod_mul(&mod_square(&short_a, &p), &short_a, &p),
                &p,
            ),
            &mod_mul(&BigUint::from(27u32), &mod_square(&short_b, &p), &p),
            &p,
        );
        if short_discriminant.is_zero() {
            return Err(PrimeMontgomeryAdapterError::CoefficientIdentityMismatch);
        }

        Ok(Self {
            p,
            montgomery_a,
            montgomery_b,
            shift_a_over_3,
            inverse_b,
            short_a,
            short_b,
        })
    }

    pub fn modulus(&self) -> &BigUint {
        &self.p
    }

    pub fn montgomery_a(&self) -> &BigUint {
        &self.montgomery_a
    }

    pub fn montgomery_b(&self) -> &BigUint {
        &self.montgomery_b
    }

    pub fn shift_a_over_3(&self) -> &BigUint {
        &self.shift_a_over_3
    }

    pub fn short_a(&self) -> &BigUint {
        &self.short_a
    }

    pub fn short_b(&self) -> &BigUint {
        &self.short_b
    }

    /// Reconstruct the adapter from its public parameters.
    pub fn validate(&self) -> Result<(), PrimeMontgomeryAdapterError> {
        let rebuilt = Self::try_new(
            self.p.clone(),
            self.montgomery_a.clone(),
            self.montgomery_b.clone(),
        )?;
        if rebuilt != *self {
            return Err(PrimeMontgomeryAdapterError::CoefficientIdentityMismatch);
        }
        Ok(())
    }

    /// Check an affine short-Weierstrass point (or its identity).
    pub fn validate_short_point(
        &self,
        point: &PrimeEllipticPointP,
    ) -> Result<(), PrimeMontgomeryAdapterError> {
        let PrimeEllipticPointP::Affine { x, y } = point else {
            return Ok(());
        };
        self.validate_affine_coordinates(x, y)?;
        if mod_square(y, &self.p) != short_rhs(x, &self.short_a, &self.short_b, &self.p) {
            return Err(PrimeMontgomeryAdapterError::PointNotOnShortModel);
        }
        Ok(())
    }

    /// Check an affine Montgomery point (or its identity).
    pub fn validate_montgomery_point(
        &self,
        point: &PrimeMontgomeryPointP,
    ) -> Result<(), PrimeMontgomeryAdapterError> {
        let PrimeMontgomeryPointP::Affine { x, y } = point else {
            return Ok(());
        };
        self.validate_affine_coordinates(x, y)?;
        let lhs = mod_mul(&self.montgomery_b, &mod_square(y, &self.p), &self.p);
        if lhs != montgomery_rhs(x, &self.montgomery_a, &self.p) {
            return Err(PrimeMontgomeryAdapterError::PointNotOnMontgomeryModel);
        }
        Ok(())
    }

    /// Map a checked affine short-Weierstrass point to Montgomery coordinates.
    pub fn short_to_montgomery(
        &self,
        point: &PrimeEllipticPointP,
    ) -> Result<PrimeMontgomeryPointP, PrimeMontgomeryAdapterError> {
        self.validate_short_point(point)?;
        let image = match point {
            PrimeEllipticPointP::Infinity => PrimeMontgomeryPointP::Infinity,
            PrimeEllipticPointP::Affine { x, y } => PrimeMontgomeryPointP::Affine {
                x: mod_sub(
                    &mod_mul(&self.montgomery_b, x, &self.p),
                    &self.shift_a_over_3,
                    &self.p,
                ),
                y: mod_mul(&self.montgomery_b, y, &self.p),
            },
        };
        self.validate_montgomery_point(&image)?;
        Ok(image)
    }

    /// Map a checked affine Montgomery point to short-Weierstrass coordinates.
    pub fn montgomery_to_short(
        &self,
        point: &PrimeMontgomeryPointP,
    ) -> Result<PrimeEllipticPointP, PrimeMontgomeryAdapterError> {
        self.validate_montgomery_point(point)?;
        let image = match point {
            PrimeMontgomeryPointP::Infinity => PrimeEllipticPointP::Infinity,
            PrimeMontgomeryPointP::Affine { x, y } => PrimeEllipticPointP::Affine {
                x: mod_mul(
                    &mod_add(x, &self.shift_a_over_3, &self.p),
                    &self.inverse_b,
                    &self.p,
                ),
                y: mod_mul(y, &self.inverse_b, &self.p),
            },
        };
        self.validate_short_point(&image)?;
        Ok(image)
    }

    /// Check a homogeneous point on the short-Weierstrass plane cubic.
    pub fn validate_short_projective(
        &self,
        point: &PrimeProjectivePointP,
    ) -> Result<(), PrimeMontgomeryAdapterError> {
        self.validate_projective_coordinates(point)?;
        let z_squared = mod_square(&point.z, &self.p);
        let lhs = mod_mul(&mod_square(&point.y, &self.p), &point.z, &self.p);
        let rhs = mod_add(
            &mod_add(
                &mod_mul(&mod_square(&point.x, &self.p), &point.x, &self.p),
                &mod_mul(
                    &self.short_a,
                    &mod_mul(&point.x, &z_squared, &self.p),
                    &self.p,
                ),
                &self.p,
            ),
            &mod_mul(
                &self.short_b,
                &mod_mul(&z_squared, &point.z, &self.p),
                &self.p,
            ),
            &self.p,
        );
        if lhs != rhs {
            return Err(PrimeMontgomeryAdapterError::PointNotOnShortModel);
        }
        Ok(())
    }

    /// Check a homogeneous point on the Montgomery plane cubic.
    pub fn validate_montgomery_projective(
        &self,
        point: &PrimeProjectivePointP,
    ) -> Result<(), PrimeMontgomeryAdapterError> {
        self.validate_projective_coordinates(point)?;
        let z_squared = mod_square(&point.z, &self.p);
        let lhs = mod_mul(
            &self.montgomery_b,
            &mod_mul(&mod_square(&point.y, &self.p), &point.z, &self.p),
            &self.p,
        );
        let rhs = mod_add(
            &mod_add(
                &mod_mul(&mod_square(&point.x, &self.p), &point.x, &self.p),
                &mod_mul(
                    &self.montgomery_a,
                    &mod_mul(&mod_square(&point.x, &self.p), &point.z, &self.p),
                    &self.p,
                ),
                &self.p,
            ),
            &mod_mul(&point.x, &z_squared, &self.p),
            &self.p,
        );
        if lhs != rhs {
            return Err(PrimeMontgomeryAdapterError::PointNotOnMontgomeryModel);
        }
        Ok(())
    }

    /// Apply `[X:Y:Z] -> [B*X-s*Z:B*Y:Z]`.
    pub fn short_projective_to_montgomery(
        &self,
        point: &PrimeProjectivePointP,
    ) -> Result<PrimeProjectivePointP, PrimeMontgomeryAdapterError> {
        self.validate_short_projective(point)?;
        let image = PrimeProjectivePointP {
            x: mod_sub(
                &mod_mul(&self.montgomery_b, &point.x, &self.p),
                &mod_mul(&self.shift_a_over_3, &point.z, &self.p),
                &self.p,
            ),
            y: mod_mul(&self.montgomery_b, &point.y, &self.p),
            z: point.z.clone(),
        };
        self.validate_montgomery_projective(&image)?;
        Ok(image)
    }

    /// Apply `[x:y:z] -> [x+s*z:y:B*z]`.
    pub fn montgomery_projective_to_short(
        &self,
        point: &PrimeProjectivePointP,
    ) -> Result<PrimeProjectivePointP, PrimeMontgomeryAdapterError> {
        self.validate_montgomery_projective(point)?;
        let image = PrimeProjectivePointP {
            x: mod_add(
                &point.x,
                &mod_mul(&self.shift_a_over_3, &point.z, &self.p),
                &self.p,
            ),
            y: point.y.clone(),
            z: mod_mul(&self.montgomery_b, &point.z, &self.p),
        };
        self.validate_short_projective(&image)?;
        Ok(image)
    }

    fn validate_affine_coordinates(
        &self,
        x: &BigUint,
        y: &BigUint,
    ) -> Result<(), PrimeMontgomeryAdapterError> {
        if x >= &self.p {
            return Err(PrimeMontgomeryAdapterError::PointCoordinateOutOfRange { coordinate: "x" });
        }
        if y >= &self.p {
            return Err(PrimeMontgomeryAdapterError::PointCoordinateOutOfRange { coordinate: "y" });
        }
        Ok(())
    }

    fn validate_projective_coordinates(
        &self,
        point: &PrimeProjectivePointP,
    ) -> Result<(), PrimeMontgomeryAdapterError> {
        for (coordinate, value) in [("X", &point.x), ("Y", &point.y), ("Z", &point.z)] {
            if value >= &self.p {
                return Err(PrimeMontgomeryAdapterError::PointCoordinateOutOfRange { coordinate });
            }
        }
        if point.x.is_zero() && point.y.is_zero() && point.z.is_zero() {
            return Err(PrimeMontgomeryAdapterError::InvalidProjectivePoint);
        }
        Ok(())
    }
}

/// A checked total projective isomorphism from a twisted or scaled Edwards
/// target to its Montgomery and short-Weierstrass models over the same field.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PrimeEdwardsAdapterP {
    p: BigUint,
    model: PrimeEdwardsModelP,
    scale: BigUint,
    effective_a: BigUint,
    effective_d: BigUint,
    montgomery_adapter: PrimeMontgomeryAdapterP,
}

impl PrimeEdwardsAdapterP {
    /// Construct the selected Edwards model and its exact Montgomery target.
    ///
    /// For a scaled model the normalized Edwards parameters are
    /// `a0=1,d0=d*c^4`; for a twisted model they are `a0=a,d0=d`.  In both
    /// cases
    ///
    /// ```text
    /// A = 2*(a0+d0)/(a0-d0),    B = 4/(a0-d0).
    /// ```
    pub fn try_new(
        p: BigUint,
        model: PrimeEdwardsModelP,
    ) -> Result<Self, PrimeEdwardsAdapterError> {
        if p <= BigUint::from(3u32) {
            return Err(PrimeMontgomeryAdapterError::UnsupportedCharacteristic.into());
        }
        match prime_proof_status(&p) {
            PrimeProofStatus::ProvedU64 | PrimeProofStatus::ProvedPsi13 => {}
            PrimeProofStatus::Composite => {
                return Err(PrimeMontgomeryAdapterError::ModulusNotPrime.into())
            }
            PrimeProofStatus::UnsupportedWithoutPrimalityCertificate => {
                return Err(
                    PrimeMontgomeryAdapterError::UnsupportedPrimalityProofRange {
                        exclusive_upper_bound_decimal: PSI13_EXCLUSIVE_BOUND_DECIMAL,
                    }
                    .into(),
                )
            }
        }

        let (scale, effective_a, effective_d) = match &model {
            PrimeEdwardsModelP::Twisted { a, d } => {
                validate_edwards_coefficient("a", a, &p)?;
                validate_edwards_coefficient("d", d, &p)?;
                (BigUint::one(), a.clone(), d.clone())
            }
            PrimeEdwardsModelP::Scaled { c, d } => {
                validate_edwards_coefficient("c", c, &p)?;
                validate_edwards_coefficient("d", d, &p)?;
                let c_squared = mod_square(c, &p);
                let c_fourth = mod_square(&c_squared, &p);
                (c.clone(), BigUint::one(), mod_mul(d, &c_fourth, &p))
            }
        };
        if scale.is_zero()
            || effective_a.is_zero()
            || effective_d.is_zero()
            || effective_a == effective_d
        {
            return Err(PrimeEdwardsAdapterError::SingularEdwardsModel);
        }

        let difference = mod_sub(&effective_a, &effective_d, &p);
        let inverse_difference =
            fp_inv(&difference, &p).ok_or(PrimeEdwardsAdapterError::CoefficientIdentityMismatch)?;
        let montgomery_a = mod_mul(
            &BigUint::from(2u32),
            &mod_mul(
                &mod_add(&effective_a, &effective_d, &p),
                &inverse_difference,
                &p,
            ),
            &p,
        );
        let montgomery_b = mod_mul(&BigUint::from(4u32), &inverse_difference, &p);
        let montgomery_adapter =
            PrimeMontgomeryAdapterP::try_new(p.clone(), montgomery_a, montgomery_b)?;

        // Recheck the identities in multiplication form, so construction does
        // not rely only on the same divisions that produced A and B.
        if mod_mul(montgomery_adapter.montgomery_b(), &difference, &p) != BigUint::from(4u32) % &p
            || mod_mul(montgomery_adapter.montgomery_a(), &difference, &p)
                != mod_mul(
                    &BigUint::from(2u32),
                    &mod_add(&effective_a, &effective_d, &p),
                    &p,
                )
        {
            return Err(PrimeEdwardsAdapterError::CoefficientIdentityMismatch);
        }

        Ok(Self {
            p,
            model,
            scale,
            effective_a,
            effective_d,
            montgomery_adapter,
        })
    }

    pub fn try_new_twisted(
        p: BigUint,
        a: BigUint,
        d: BigUint,
    ) -> Result<Self, PrimeEdwardsAdapterError> {
        Self::try_new(p, PrimeEdwardsModelP::Twisted { a, d })
    }

    pub fn try_new_scaled(
        p: BigUint,
        c: BigUint,
        d: BigUint,
    ) -> Result<Self, PrimeEdwardsAdapterError> {
        Self::try_new(p, PrimeEdwardsModelP::Scaled { c, d })
    }

    pub fn modulus(&self) -> &BigUint {
        &self.p
    }

    pub fn model(&self) -> &PrimeEdwardsModelP {
        &self.model
    }

    /// The scale `c` in the total branch formulas (`c=1` for twisted models).
    pub fn scale(&self) -> &BigUint {
        &self.scale
    }

    pub fn effective_a(&self) -> &BigUint {
        &self.effective_a
    }

    pub fn effective_d(&self) -> &BigUint {
        &self.effective_d
    }

    pub fn montgomery_adapter(&self) -> &PrimeMontgomeryAdapterP {
        &self.montgomery_adapter
    }

    pub fn short_a(&self) -> &BigUint {
        self.montgomery_adapter.short_a()
    }

    pub fn short_b(&self) -> &BigUint {
        self.montgomery_adapter.short_b()
    }

    /// Reconstruct the adapter from its public parameters.
    pub fn validate(&self) -> Result<(), PrimeEdwardsAdapterError> {
        let rebuilt = Self::try_new(self.p.clone(), self.model.clone())?;
        if rebuilt != *self {
            return Err(PrimeEdwardsAdapterError::CoefficientIdentityMismatch);
        }
        Ok(())
    }

    /// Check both defining quadrics of a four-coordinate Edwards point.
    pub fn validate_edwards_point(
        &self,
        point: &PrimeEdwardsProjectivePointP,
    ) -> Result<(), PrimeEdwardsAdapterError> {
        for (coordinate, value) in [
            ("X", &point.x),
            ("Y", &point.y),
            ("Z", &point.z),
            ("T", &point.t),
        ] {
            if value >= &self.p {
                return Err(PrimeEdwardsAdapterError::PointCoordinateOutOfRange { coordinate });
            }
        }
        if point.x.is_zero() && point.y.is_zero() && point.z.is_zero() && point.t.is_zero() {
            return Err(PrimeEdwardsAdapterError::InvalidProjectivePoint);
        }

        let x_squared = mod_square(&point.x, &self.p);
        let y_squared = mod_square(&point.y, &self.p);
        let z_squared = mod_square(&point.z, &self.p);
        let t_squared = mod_square(&point.t, &self.p);
        let first_quadric_holds = match &self.model {
            PrimeEdwardsModelP::Twisted { a, d } => {
                mod_add(&mod_mul(a, &x_squared, &self.p), &y_squared, &self.p)
                    == mod_add(&z_squared, &mod_mul(d, &t_squared, &self.p), &self.p)
            }
            PrimeEdwardsModelP::Scaled { c, d } => {
                let c_squared = mod_square(c, &self.p);
                mod_add(&x_squared, &y_squared, &self.p)
                    == mod_mul(
                        &c_squared,
                        &mod_add(&z_squared, &mod_mul(d, &t_squared, &self.p), &self.p),
                        &self.p,
                    )
            }
        };
        let graph_quadric_holds =
            mod_mul(&point.x, &point.y, &self.p) == mod_mul(&point.z, &point.t, &self.p);
        if !first_quadric_holds || !graph_quadric_holds {
            return Err(PrimeEdwardsAdapterError::PointNotOnEdwardsModel);
        }
        Ok(())
    }

    /// Alias used by projective callers that keep the model in the adapter.
    pub fn validate_projective(
        &self,
        point: &PrimeEdwardsProjectivePointP,
    ) -> Result<(), PrimeEdwardsAdapterError> {
        self.validate_edwards_point(point)
    }

    /// Return the unique representative normalized by `Z`, then `X`, then
    /// `Y`.  A valid point always has at least one of those coordinates
    /// nonzero under the admitted nonsingularity conditions.
    pub fn canonicalize_projective(
        &self,
        point: &PrimeEdwardsProjectivePointP,
    ) -> Result<PrimeEdwardsProjectivePointP, PrimeEdwardsAdapterError> {
        self.validate_edwards_point(point)?;
        let pivot = if !point.z.is_zero() {
            &point.z
        } else if !point.x.is_zero() {
            &point.x
        } else if !point.y.is_zero() {
            &point.y
        } else {
            return Err(PrimeEdwardsAdapterError::InvalidProjectivePoint);
        };
        let inverse =
            fp_inv(pivot, &self.p).ok_or(PrimeEdwardsAdapterError::CoefficientIdentityMismatch)?;
        let canonical = PrimeEdwardsProjectivePointP {
            x: mod_mul(&point.x, &inverse, &self.p),
            y: mod_mul(&point.y, &inverse, &self.p),
            z: mod_mul(&point.z, &inverse, &self.p),
            t: mod_mul(&point.t, &inverse, &self.p),
        };
        self.validate_edwards_point(&canonical)?;
        Ok(canonical)
    }

    /// Compare all six projective minors of two checked P3 representatives.
    pub fn projectively_equal(
        &self,
        left: &PrimeEdwardsProjectivePointP,
        right: &PrimeEdwardsProjectivePointP,
    ) -> Result<bool, PrimeEdwardsAdapterError> {
        self.validate_edwards_point(left)?;
        self.validate_edwards_point(right)?;
        let left_coordinates = [&left.x, &left.y, &left.z, &left.t];
        let right_coordinates = [&right.x, &right.y, &right.z, &right.t];
        for i in 0..left_coordinates.len() {
            for j in i + 1..left_coordinates.len() {
                if mod_mul(left_coordinates[i], right_coordinates[j], &self.p)
                    != mod_mul(left_coordinates[j], right_coordinates[i], &self.p)
                {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Embed an affine Edwards point as `[x:y:1:x*y]` and check both quadrics.
    pub fn affine_to_projective(
        &self,
        x: &BigUint,
        y: &BigUint,
    ) -> Result<PrimeEdwardsProjectivePointP, PrimeEdwardsAdapterError> {
        if x >= &self.p {
            return Err(PrimeEdwardsAdapterError::PointCoordinateOutOfRange { coordinate: "x" });
        }
        if y >= &self.p {
            return Err(PrimeEdwardsAdapterError::PointCoordinateOutOfRange { coordinate: "y" });
        }
        let point = PrimeEdwardsProjectivePointP {
            x: x.clone(),
            y: y.clone(),
            z: BigUint::one(),
            t: mod_mul(x, y, &self.p),
        };
        self.validate_edwards_point(&point)?;
        Ok(point)
    }

    /// Recover affine `(x,y)` from the `Z != 0` chart.
    pub fn projective_to_affine(
        &self,
        point: &PrimeEdwardsProjectivePointP,
    ) -> Result<(BigUint, BigUint), PrimeEdwardsAdapterError> {
        self.validate_edwards_point(point)?;
        if point.z.is_zero() {
            return Err(PrimeEdwardsAdapterError::ProjectivePointNotAffine);
        }
        let inverse_z = fp_inv(&point.z, &self.p)
            .ok_or(PrimeEdwardsAdapterError::CoefficientIdentityMismatch)?;
        Ok((
            mod_mul(&point.x, &inverse_z, &self.p),
            mod_mul(&point.y, &inverse_z, &self.p),
        ))
    }

    pub fn identity(&self) -> PrimeEdwardsProjectivePointP {
        PrimeEdwardsProjectivePointP {
            x: BigUint::zero(),
            y: self.scale.clone(),
            z: BigUint::one(),
            t: BigUint::zero(),
        }
    }

    pub fn rational_two_torsion(&self) -> PrimeEdwardsProjectivePointP {
        PrimeEdwardsProjectivePointP {
            x: BigUint::zero(),
            y: mod_neg(&self.scale, &self.p),
            z: BigUint::one(),
            t: BigUint::zero(),
        }
    }

    /// Apply the branch-complete Montgomery-to-Edwards formulas once.
    ///
    /// This helper validates both endpoints but deliberately does not call the
    /// inverse.  Public conversion methods pair it with the inverse helper and
    /// enforce the corresponding projective round trip without recursion.
    fn montgomery_projective_to_edwards_once(
        &self,
        point: &PrimeProjectivePointP,
    ) -> Result<PrimeEdwardsProjectivePointP, PrimeEdwardsAdapterError> {
        self.montgomery_adapter
            .validate_montgomery_projective(point)?;
        let image = if point.x.is_zero() && point.z.is_zero() {
            self.identity()
        } else if point.x.is_zero() && point.y.is_zero() {
            self.rational_two_torsion()
        } else {
            let u_plus_v = mod_add(&point.x, &point.z, &self.p);
            let u_minus_v = mod_sub(&point.x, &point.z, &self.p);
            let c_squared = mod_square(&self.scale, &self.p);
            PrimeEdwardsProjectivePointP {
                x: mod_mul(&self.scale, &mod_mul(&point.x, &u_plus_v, &self.p), &self.p),
                y: mod_mul(
                    &self.scale,
                    &mod_mul(&point.y, &u_minus_v, &self.p),
                    &self.p,
                ),
                z: mod_mul(&point.y, &u_plus_v, &self.p),
                t: mod_mul(&c_squared, &mod_mul(&point.x, &u_minus_v, &self.p), &self.p),
            }
        };
        self.canonicalize_projective(&image)
    }

    /// Apply the complete inverse atlas from Edwards P3 to Montgomery P2 once.
    fn edwards_to_montgomery_projective_once(
        &self,
        point: &PrimeEdwardsProjectivePointP,
    ) -> Result<PrimeProjectivePointP, PrimeEdwardsAdapterError> {
        self.validate_edwards_point(point)?;
        let c_x = mod_mul(&self.scale, &point.x, &self.p);
        let c_y = mod_mul(&self.scale, &point.y, &self.p);
        let c_z = mod_mul(&self.scale, &point.z, &self.p);
        let image = if point.z.is_zero() && point.x.is_zero() {
            PrimeProjectivePointP {
                x: mod_neg(&point.t, &self.p),
                y: mod_neg(&c_y, &self.p),
                z: point.t.clone(),
            }
        } else if point.z.is_zero() && point.y.is_zero() {
            PrimeProjectivePointP {
                x: mod_add(&c_x, &point.t, &self.p),
                y: BigUint::zero(),
                z: mod_sub(&c_x, &point.t, &self.p),
            }
        } else if point.x.is_zero() && point.y == mod_neg(&c_z, &self.p) {
            PrimeProjectivePointP {
                x: BigUint::zero(),
                y: BigUint::zero(),
                z: BigUint::one(),
            }
        } else {
            let c_z_plus_y = mod_add(&c_z, &point.y, &self.p);
            let c_z_minus_y = mod_sub(&c_z, &point.y, &self.p);
            PrimeProjectivePointP {
                x: mod_mul(&point.x, &c_z_plus_y, &self.p),
                y: mod_mul(&c_z, &c_z_plus_y, &self.p),
                z: mod_mul(&point.x, &c_z_minus_y, &self.p),
            }
        };
        self.montgomery_adapter
            .validate_montgomery_projective(&image)?;
        Ok(image)
    }

    fn plane_projectively_equal(
        &self,
        left: &PrimeProjectivePointP,
        right: &PrimeProjectivePointP,
    ) -> bool {
        let left_coordinates = [&left.x, &left.y, &left.z];
        let right_coordinates = [&right.x, &right.y, &right.z];
        for i in 0..left_coordinates.len() {
            for j in i + 1..left_coordinates.len() {
                if mod_mul(left_coordinates[i], right_coordinates[j], &self.p)
                    != mod_mul(left_coordinates[j], right_coordinates[i], &self.p)
                {
                    return false;
                }
            }
        }
        true
    }

    fn require_plane_round_trip(
        &self,
        input: &PrimeProjectivePointP,
        recovered: &PrimeProjectivePointP,
        direction: &'static str,
    ) -> Result<(), PrimeEdwardsAdapterError> {
        if !self.plane_projectively_equal(input, recovered) {
            return Err(PrimeEdwardsAdapterError::ProjectiveRoundTripMismatch { direction });
        }
        Ok(())
    }

    fn require_edwards_round_trip(
        &self,
        input: &PrimeEdwardsProjectivePointP,
        recovered: &PrimeEdwardsProjectivePointP,
        direction: &'static str,
    ) -> Result<(), PrimeEdwardsAdapterError> {
        if !self.projectively_equal(input, recovered)? {
            return Err(PrimeEdwardsAdapterError::ProjectiveRoundTripMismatch { direction });
        }
        Ok(())
    }

    /// Apply the branch-complete Montgomery-to-Edwards projective map and
    /// verify the inverse composition up to projective scale.
    pub fn montgomery_projective_to_edwards(
        &self,
        point: &PrimeProjectivePointP,
    ) -> Result<PrimeEdwardsProjectivePointP, PrimeEdwardsAdapterError> {
        let image = self.montgomery_projective_to_edwards_once(point)?;
        let recovered = self.edwards_to_montgomery_projective_once(&image)?;
        self.require_plane_round_trip(point, &recovered, "Montgomery -> Edwards -> Montgomery")?;
        Ok(image)
    }

    /// Apply the complete inverse atlas from Edwards P3 to Montgomery P2 and
    /// verify the forward composition up to projective scale.
    pub fn edwards_to_montgomery_projective(
        &self,
        point: &PrimeEdwardsProjectivePointP,
    ) -> Result<PrimeProjectivePointP, PrimeEdwardsAdapterError> {
        let image = self.edwards_to_montgomery_projective_once(point)?;
        let recovered = self.montgomery_projective_to_edwards_once(&image)?;
        self.require_edwards_round_trip(point, &recovered, "Edwards -> Montgomery -> Edwards")?;
        Ok(image)
    }

    /// Map an affine Montgomery point (including infinity) to Edwards P3.
    pub fn montgomery_to_edwards(
        &self,
        point: &PrimeMontgomeryPointP,
    ) -> Result<PrimeEdwardsProjectivePointP, PrimeEdwardsAdapterError> {
        self.montgomery_adapter.validate_montgomery_point(point)?;
        let projective = match point {
            PrimeMontgomeryPointP::Infinity => PrimeProjectivePointP {
                x: BigUint::zero(),
                y: BigUint::one(),
                z: BigUint::zero(),
            },
            PrimeMontgomeryPointP::Affine { x, y } => PrimeProjectivePointP {
                x: x.clone(),
                y: y.clone(),
                z: BigUint::one(),
            },
        };
        self.montgomery_projective_to_edwards(&projective)
    }

    /// Map any checked Edwards P3 point to an affine Montgomery point or its
    /// identity.  Boundary Edwards points are handled by the inverse atlas
    /// before this affine projection.
    pub fn edwards_to_montgomery(
        &self,
        point: &PrimeEdwardsProjectivePointP,
    ) -> Result<PrimeMontgomeryPointP, PrimeEdwardsAdapterError> {
        let projective = self.edwards_to_montgomery_projective(point)?;
        let image = if projective.z.is_zero() {
            PrimeMontgomeryPointP::Infinity
        } else {
            let inverse_z = fp_inv(&projective.z, &self.p)
                .ok_or(PrimeEdwardsAdapterError::CoefficientIdentityMismatch)?;
            PrimeMontgomeryPointP::Affine {
                x: mod_mul(&projective.x, &inverse_z, &self.p),
                y: mod_mul(&projective.y, &inverse_z, &self.p),
            }
        };
        self.montgomery_adapter.validate_montgomery_point(&image)?;
        Ok(image)
    }

    pub fn short_to_edwards(
        &self,
        point: &PrimeEllipticPointP,
    ) -> Result<PrimeEdwardsProjectivePointP, PrimeEdwardsAdapterError> {
        self.montgomery_adapter.validate_short_point(point)?;
        let projective = match point {
            PrimeEllipticPointP::Infinity => PrimeProjectivePointP {
                x: BigUint::zero(),
                y: BigUint::one(),
                z: BigUint::zero(),
            },
            PrimeEllipticPointP::Affine { x, y } => PrimeProjectivePointP {
                x: x.clone(),
                y: y.clone(),
                z: BigUint::one(),
            },
        };
        self.short_projective_to_edwards(&projective)
    }

    pub fn edwards_to_short(
        &self,
        point: &PrimeEdwardsProjectivePointP,
    ) -> Result<PrimeEllipticPointP, PrimeEdwardsAdapterError> {
        let projective = self.edwards_to_short_projective(point)?;
        let image = if projective.z.is_zero() {
            PrimeEllipticPointP::Infinity
        } else {
            let inverse_z = fp_inv(&projective.z, &self.p)
                .ok_or(PrimeEdwardsAdapterError::CoefficientIdentityMismatch)?;
            PrimeEllipticPointP::Affine {
                x: mod_mul(&projective.x, &inverse_z, &self.p),
                y: mod_mul(&projective.y, &inverse_z, &self.p),
            }
        };
        self.montgomery_adapter.validate_short_point(&image)?;
        Ok(image)
    }

    fn short_projective_to_edwards_once(
        &self,
        point: &PrimeProjectivePointP,
    ) -> Result<PrimeEdwardsProjectivePointP, PrimeEdwardsAdapterError> {
        let montgomery = self
            .montgomery_adapter
            .short_projective_to_montgomery(point)?;
        self.montgomery_projective_to_edwards_once(&montgomery)
    }

    fn edwards_to_short_projective_once(
        &self,
        point: &PrimeEdwardsProjectivePointP,
    ) -> Result<PrimeProjectivePointP, PrimeEdwardsAdapterError> {
        let montgomery = self.edwards_to_montgomery_projective_once(point)?;
        Ok(self
            .montgomery_adapter
            .montgomery_projective_to_short(&montgomery)?)
    }

    pub fn short_projective_to_edwards(
        &self,
        point: &PrimeProjectivePointP,
    ) -> Result<PrimeEdwardsProjectivePointP, PrimeEdwardsAdapterError> {
        let image = self.short_projective_to_edwards_once(point)?;
        let recovered = self.edwards_to_short_projective_once(&image)?;
        self.require_plane_round_trip(point, &recovered, "short -> Edwards -> short")?;
        Ok(image)
    }

    pub fn edwards_to_short_projective(
        &self,
        point: &PrimeEdwardsProjectivePointP,
    ) -> Result<PrimeProjectivePointP, PrimeEdwardsAdapterError> {
        let image = self.edwards_to_short_projective_once(point)?;
        let recovered = self.short_projective_to_edwards_once(&image)?;
        self.require_edwards_round_trip(point, &recovered, "Edwards -> short -> Edwards")?;
        Ok(image)
    }

    /// Checked Edwards negation, evaluated through the short target group.
    pub fn checked_target_neg(
        &self,
        point: &PrimeEdwardsProjectivePointP,
    ) -> Result<PrimeEdwardsProjectivePointP, PrimeEdwardsAdapterError> {
        let short = self.edwards_to_short(point)?;
        let negated = match short {
            PrimeEllipticPointP::Infinity => PrimeEllipticPointP::Infinity,
            PrimeEllipticPointP::Affine { x, y } => PrimeEllipticPointP::Affine {
                x,
                y: mod_neg(&y, &self.p),
            },
        };
        self.short_to_edwards(&negated)
    }

    /// Checked Edwards addition, including every exceptional projective chart.
    pub fn checked_target_add(
        &self,
        left: &PrimeEdwardsProjectivePointP,
        right: &PrimeEdwardsProjectivePointP,
    ) -> Result<PrimeEdwardsProjectivePointP, PrimeEdwardsAdapterError> {
        let short_left = self.edwards_to_short(left)?;
        let short_right = self.edwards_to_short(right)?;
        let sum = self.checked_short_add(&short_left, &short_right)?;
        self.short_to_edwards(&sum)
    }

    pub fn checked_target_scalar_mul(
        &self,
        point: &PrimeEdwardsProjectivePointP,
        scalar: &BigUint,
    ) -> Result<PrimeEdwardsProjectivePointP, PrimeEdwardsAdapterError> {
        self.validate_edwards_point(point)?;
        let mut accumulator = self.identity();
        let mut addend = self.canonicalize_projective(point)?;
        for bit in 0..scalar.bits() {
            if scalar.bit(bit) {
                accumulator = self.checked_target_add(&accumulator, &addend)?;
            }
            if bit + 1 < scalar.bits() {
                addend = self.checked_target_add(&addend, &addend)?;
            }
        }
        Ok(accumulator)
    }

    fn checked_short_add(
        &self,
        left: &PrimeEllipticPointP,
        right: &PrimeEllipticPointP,
    ) -> Result<PrimeEllipticPointP, PrimeEdwardsAdapterError> {
        self.montgomery_adapter.validate_short_point(left)?;
        self.montgomery_adapter.validate_short_point(right)?;
        let (x1, y1, x2, y2) = match (left, right) {
            (PrimeEllipticPointP::Infinity, _) => return Ok(right.clone()),
            (_, PrimeEllipticPointP::Infinity) => return Ok(left.clone()),
            (
                PrimeEllipticPointP::Affine { x: x1, y: y1 },
                PrimeEllipticPointP::Affine { x: x2, y: y2 },
            ) => (x1, y1, x2, y2),
        };
        let lambda = if x1 == x2 {
            if mod_add(y1, y2, &self.p).is_zero() {
                return Ok(PrimeEllipticPointP::Infinity);
            }
            let numerator = mod_add(
                &mod_mul(&BigUint::from(3u32), &mod_square(x1, &self.p), &self.p),
                self.short_a(),
                &self.p,
            );
            let denominator = mod_mul(&BigUint::from(2u32), y1, &self.p);
            let inverse = fp_inv(&denominator, &self.p)
                .ok_or(PrimeEdwardsAdapterError::CoefficientIdentityMismatch)?;
            mod_mul(&numerator, &inverse, &self.p)
        } else {
            let numerator = mod_sub(y2, y1, &self.p);
            let denominator = mod_sub(x2, x1, &self.p);
            let inverse = fp_inv(&denominator, &self.p)
                .ok_or(PrimeEdwardsAdapterError::CoefficientIdentityMismatch)?;
            mod_mul(&numerator, &inverse, &self.p)
        };
        let x3 = mod_sub(
            &mod_sub(&mod_square(&lambda, &self.p), x1, &self.p),
            x2,
            &self.p,
        );
        let y3 = mod_sub(
            &mod_mul(&lambda, &mod_sub(x1, &x3, &self.p), &self.p),
            y1,
            &self.p,
        );
        let sum = PrimeEllipticPointP::Affine { x: x3, y: y3 };
        self.montgomery_adapter.validate_short_point(&sum)?;
        Ok(sum)
    }
}

fn validate_edwards_coefficient(
    coefficient: &'static str,
    value: &BigUint,
    p: &BigUint,
) -> Result<(), PrimeEdwardsAdapterError> {
    if value >= p {
        return Err(PrimeEdwardsAdapterError::NonCanonicalCoefficient { coefficient });
    }
    Ok(())
}

fn mod_add(left: &BigUint, right: &BigUint, p: &BigUint) -> BigUint {
    (left + right) % p
}

fn mod_sub(left: &BigUint, right: &BigUint, p: &BigUint) -> BigUint {
    (left + p - right % p) % p
}

fn mod_mul(left: &BigUint, right: &BigUint, p: &BigUint) -> BigUint {
    (left * right) % p
}

fn mod_square(value: &BigUint, p: &BigUint) -> BigUint {
    mod_mul(value, value, p)
}

fn mod_neg(value: &BigUint, p: &BigUint) -> BigUint {
    if value.is_zero() {
        BigUint::zero()
    } else {
        p - value
    }
}

fn short_rhs(x: &BigUint, a: &BigUint, b: &BigUint, p: &BigUint) -> BigUint {
    mod_add(
        &mod_add(&mod_mul(&mod_square(x, p), x, p), &mod_mul(a, x, p), p),
        b,
        p,
    )
}

fn montgomery_rhs(x: &BigUint, a: &BigUint, p: &BigUint) -> BigUint {
    mod_add(
        &mod_add(
            &mod_mul(&mod_square(x, p), x, p),
            &mod_mul(a, &mod_square(x, p), p),
            p,
        ),
        x,
        p,
    )
}
