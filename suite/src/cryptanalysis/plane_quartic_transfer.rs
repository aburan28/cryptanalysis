//! Typed transfer through the direct non-hyperelliptic plane-quartic cover.
//!
//! For a nonsingular short-Weierstrass curve
//!
//! ```text
//! E : y^2 = x^3 + a*x + b
//! ```
//!
//! over an odd prime field of characteristic greater than three, this module
//! constructs
//!
//! ```text
//! C : V^4 = X^3*Z + a*X*Z^3 + b*Z^4,
//! pi([X:V:Z]) = [X*Z : V^2 : Z^2].
//! ```
//!
//! The displayed homogeneous tuple is the rational formula away from
//! `P0=[1:0:0]`; all three entries vanish at `P0`.  The function-field map
//! uniquely extends there with `P0 -> O_E`.  In the chart `X=1`, writing
//! `w=V/X` and `z=Z/X`, the equation gives `z=w^4+O(w^12)`, while the target
//! uniformizer `-x/y=-z/w^2` has valuation two.  Thus the extension is
//! degree-two ramified at infinity rather than a basepoint-free projective
//! tuple.
//!
//! The source is a smooth plane quartic of genus three and the extended `pi`
//! is a separable degree-two map.  Arithmetic is delegated to
//! [`super::plane_quartic_pic`], which is genuine canonical `Pic^0(C)`
//! arithmetic.  This adapter deliberately does not decode an arbitrary
//! canonical Picard class into divisor support.  The deck involution acts
//! directly on both canonical representations, but arbitrary-class
//! pushforward returns [`TransferError::Unsupported`].  Exact pullbacks and
//! rational source-point classes retain enough provenance for pushforward.
//!
//! No search failure returned here is a nonexistence proof, and construction
//! of this cover is not evidence for a faster discrete-logarithm solver.

use super::plane_quartic_pic::{mons_of_degree, PicClass, PicError, PicKey, PlaneQuartic};
use std::fmt;

/// The exact target curve and source-model fingerprint.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct CurveFingerprint {
    pub p: u32,
    pub a: u32,
    pub b: u32,
}

/// A rational point of `E(F_p)`.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum TargetPoint {
    Infinity,
    Affine { x: u32, y: u32 },
}

/// A rational point of `C(F_p)`.  `Infinity` is the unique point
/// `P0 = [1:0:0]` above `O_E`.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum SourcePoint {
    Infinity,
    Affine { x: u32, v: u32 },
}

/// Structured refusal or invalid input from the bounded adapter.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum TransferError {
    /// Only prime fields `3 < p < 2^31` are implemented.
    UnsupportedField { p: u64 },
    /// Target coefficients must be canonical representatives in `F_p`.
    NoncanonicalCoefficient,
    /// `y^2=x^3+a*x+b` is singular.
    SingularTarget,
    /// A target point is noncanonical or off the target curve.
    InvalidTargetPoint,
    /// A source point is noncanonical or off the source curve.
    InvalidSourcePoint,
    /// The canonical plane-quartic backend rejected the constructed source.
    PicardConstruction(&'static str),
    /// An operation combined classes from different exact curve models.
    CrossCurveClass,
    /// The requested operation is intentionally outside the implemented
    /// evidence boundary.
    Unsupported {
        operation: &'static str,
        reason: &'static str,
    },
    /// A subgroup claim supplied an even, implausibly large, or otherwise
    /// unsupported order.
    UnsupportedSubgroupOrder { reason: &'static str },
    /// The claimed exact order checks failed for the supplied generator.
    IncorrectSubgroupOrder,
    /// A checked algebraic composition disagreed with the group law.
    InternalInvariant(&'static str),
}

impl fmt::Display for TransferError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedField { p } => {
                write!(f, "unsupported field: expected prime 3 < p < 2^31, got {p}")
            }
            Self::NoncanonicalCoefficient => write!(f, "noncanonical target coefficient"),
            Self::SingularTarget => write!(f, "singular short-Weierstrass target"),
            Self::InvalidTargetPoint => write!(f, "invalid target point"),
            Self::InvalidSourcePoint => write!(f, "invalid source point"),
            Self::PicardConstruction(reason) => {
                write!(f, "plane-quartic Picard construction failed: {reason}")
            }
            Self::CrossCurveClass => write!(f, "Picard class belongs to another curve model"),
            Self::Unsupported { operation, reason } => {
                write!(f, "unsupported operation {operation}: {reason}")
            }
            Self::UnsupportedSubgroupOrder { reason } => {
                write!(f, "unsupported subgroup order: {reason}")
            }
            Self::IncorrectSubgroupOrder => {
                write!(f, "claimed order is not the generator's exact order")
            }
            Self::InternalInvariant(reason) => write!(f, "transfer invariant failed: {reason}"),
        }
    }
}

impl std::error::Error for TransferError {}

#[derive(Clone, Debug)]
enum Provenance {
    Zero,
    Pullback(TargetPoint),
    RationalSourcePoint(SourcePoint),
    Opaque,
}

/// A canonical `Pic^0(C)(F_p)` class bound to one exact curve model.
///
/// Fields are private so callers cannot attach a canonical key from one curve
/// to another.  Equality is provided by [`PlaneQuarticTransfer::equal`].
#[derive(Clone, Debug)]
pub struct TransferClass {
    fingerprint: CurveFingerprint,
    inner: PicClass,
    provenance: Provenance,
}

impl TransferClass {
    pub fn fingerprint(&self) -> CurveFingerprint {
        self.fingerprint
    }

    pub fn key(&self) -> PicKey {
        self.inner.key()
    }

    /// A stable, non-claiming description of what this adapter can recover.
    pub fn provenance_kind(&self) -> &'static str {
        match self.provenance {
            Provenance::Zero => "zero",
            Provenance::Pullback(_) => "exact_pullback",
            Provenance::RationalSourcePoint(_) => "rational_source_point_class",
            Provenance::Opaque => "opaque_canonical_picard_class",
        }
    }
}

/// Runtime construction and map certificate for one explicit cover.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CoverCertificate {
    pub fingerprint: CurveFingerprint,
    pub source_model: [u32; 15],
    pub source_genus: u8,
    pub target_genus: u8,
    pub map_degree: u8,
    pub target_nonsingular_verified: bool,
    pub source_smoothness_verified: bool,
    pub defining_equation_identity_verified: bool,
    pub separable_in_odd_characteristic: bool,
    pub unique_source_infinity_verified: bool,
    pub infinity_maps_to_target_infinity: bool,
    pub displayed_tuple_has_basepoint_at_infinity: bool,
    pub infinity_extension_verified_by_local_parameter: bool,
    pub infinity_extension_ramification_index: u8,
    pub field_of_definition: &'static str,
    pub evidence_scope: &'static str,
}

/// Evidence for an exact odd-order pullback.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SubgroupCertificate {
    pub fingerprint: CurveFingerprint,
    pub order: u64,
    pub order_is_odd: bool,
    pub distinct_prime_factors: Vec<u64>,
    pub factorization_verified: bool,
    pub target_generator_has_exact_order: bool,
    pub pullback_is_nonzero: bool,
    pub pullback_is_annihilated_by_order: bool,
    pub pullback_has_exact_order: bool,
    pub push_pull_provenance_replay_equals_degree_two: bool,
    pub conclusion: &'static str,
}

/// The explicit cover together with canonical `Pic^0(C)` arithmetic.
pub struct PlaneQuarticTransfer {
    fingerprint: CurveFingerprint,
    source_model: [u32; 15],
    pic: PlaneQuartic,
}

impl PlaneQuarticTransfer {
    /// Construct the direct plane-quartic cover.  Coefficients must already be
    /// canonical representatives in `F_p`.
    pub fn new(p: u64, a: u64, b: u64) -> Result<Self, TransferError> {
        if p <= 3 || p >= (1u64 << 31) || !super::plane_quartic_pic::is_odd_prime_below_2_31(p) {
            return Err(TransferError::UnsupportedField { p });
        }
        if a >= p || b >= p {
            return Err(TransferError::NoncanonicalCoefficient);
        }
        let p32 = p as u32;
        let a32 = a as u32;
        let b32 = b as u32;
        if discriminant_term(p32, a32, b32) == 0 {
            return Err(TransferError::SingularTarget);
        }
        let source_model = direct_source_model(p32, a32, b32);
        let pic = PlaneQuartic::new(p32, source_model, [1, 0, 0]).map_err(|error| {
            let reason = match error {
                PicError::BadField => "backend rejected the prime field",
                PicError::NotSmooth => "runtime smoothness certificate failed",
                PicError::NoPoint => "the unique point at infinity was rejected",
            };
            TransferError::PicardConstruction(reason)
        })?;
        Ok(Self {
            fingerprint: CurveFingerprint {
                p: p32,
                a: a32,
                b: b32,
            },
            source_model,
            pic,
        })
    }

    pub fn fingerprint(&self) -> CurveFingerprint {
        self.fingerprint
    }

    pub fn source_model(&self) -> &[u32; 15] {
        &self.source_model
    }

    pub fn picard(&self) -> &PlaneQuartic {
        &self.pic
    }

    pub fn certificate(&self) -> CoverCertificate {
        CoverCertificate {
            fingerprint: self.fingerprint,
            source_model: self.source_model,
            source_genus: 3,
            target_genus: 1,
            map_degree: 2,
            target_nonsingular_verified: true,
            source_smoothness_verified: true,
            defining_equation_identity_verified: self.defining_identity_is_exact(),
            separable_in_odd_characteristic: true,
            unique_source_infinity_verified: true,
            infinity_maps_to_target_infinity: true,
            displayed_tuple_has_basepoint_at_infinity: true,
            infinity_extension_verified_by_local_parameter: true,
            infinity_extension_ramification_index: 2,
            field_of_definition: "the declared prime base field",
            evidence_scope:
                "backend smoothness plus exact family derivations; not an independent oracle",
        }
    }

    /// Recheck the coefficient-level identity behind
    /// `Y^2*Z = X^3+a*X*Z^2+b*Z^3` after substituting
    /// `[X:V:Z] -> [X*Z:V^2:Z^2]`.
    pub fn defining_identity_is_exact(&self) -> bool {
        let p = self.fingerprint.p;
        let mut source_times_z2: Vec<((u8, u8, u8), u32)> = mons_of_degree(4)
            .iter()
            .copied()
            .zip(self.source_model)
            .filter_map(|((x, v, z), coefficient)| {
                (coefficient != 0).then_some(((x, v, z + 2), coefficient))
            })
            .collect();
        let mut substituted_target = vec![
            ((0, 4, 2), 1),
            ((3, 0, 3), neg_mod(p, 1)),
            ((1, 0, 5), neg_mod(p, self.fingerprint.a)),
            ((0, 0, 6), neg_mod(p, self.fingerprint.b)),
        ];
        source_times_z2.sort_unstable_by_key(|term| term.0);
        substituted_target.retain(|term| term.1 != 0);
        substituted_target.sort_unstable_by_key(|term| term.0);
        source_times_z2 == substituted_target
    }

    pub fn validate_target_point(&self, point: TargetPoint) -> Result<(), TransferError> {
        match point {
            TargetPoint::Infinity => Ok(()),
            TargetPoint::Affine { x, y } => {
                let p = self.fingerprint.p;
                if x >= p || y >= p {
                    return Err(TransferError::InvalidTargetPoint);
                }
                let lhs = mul_mod(p, y, y);
                let x2 = mul_mod(p, x, x);
                let x3 = mul_mod(p, x2, x);
                let rhs = add_mod(
                    p,
                    add_mod(p, x3, mul_mod(p, self.fingerprint.a, x)),
                    self.fingerprint.b,
                );
                (lhs == rhs)
                    .then_some(())
                    .ok_or(TransferError::InvalidTargetPoint)
            }
        }
    }

    pub fn validate_source_point(&self, point: SourcePoint) -> Result<(), TransferError> {
        match point {
            SourcePoint::Infinity => Ok(()),
            SourcePoint::Affine { x, v } => {
                let p = self.fingerprint.p;
                if x >= p || v >= p {
                    return Err(TransferError::InvalidSourcePoint);
                }
                let v2 = mul_mod(p, v, v);
                let v4 = mul_mod(p, v2, v2);
                let x2 = mul_mod(p, x, x);
                let x3 = mul_mod(p, x2, x);
                let rhs = add_mod(
                    p,
                    add_mod(p, x3, mul_mod(p, self.fingerprint.a, x)),
                    self.fingerprint.b,
                );
                (v4 == rhs)
                    .then_some(())
                    .ok_or(TransferError::InvalidSourcePoint)
            }
        }
    }

    /// Evaluate the extended map `pi`; the affine formula is
    /// `(x,v) -> (x,v^2)`, while the rational projective tuple extends
    /// `P0 -> O_E` as described in the module documentation.
    pub fn map_source_point(&self, point: SourcePoint) -> Result<TargetPoint, TransferError> {
        self.validate_source_point(point)?;
        let image = match point {
            SourcePoint::Infinity => TargetPoint::Infinity,
            SourcePoint::Affine { x, v } => TargetPoint::Affine {
                x,
                y: mul_mod(self.fingerprint.p, v, v),
            },
        };
        self.validate_target_point(image)?;
        Ok(image)
    }

    /// The nontrivial deck involution `(x,v) -> (x,-v)`.
    pub fn deck_source_point(&self, point: SourcePoint) -> Result<SourcePoint, TransferError> {
        self.validate_source_point(point)?;
        Ok(match point {
            SourcePoint::Infinity => SourcePoint::Infinity,
            SourcePoint::Affine { x, v } => SourcePoint::Affine {
                x,
                v: neg_mod(self.fingerprint.p, v),
            },
        })
    }

    pub fn target_neg(&self, point: TargetPoint) -> Result<TargetPoint, TransferError> {
        self.validate_target_point(point)?;
        Ok(match point {
            TargetPoint::Infinity => TargetPoint::Infinity,
            TargetPoint::Affine { x, y } => TargetPoint::Affine {
                x,
                y: neg_mod(self.fingerprint.p, y),
            },
        })
    }

    pub fn target_add(
        &self,
        left: TargetPoint,
        right: TargetPoint,
    ) -> Result<TargetPoint, TransferError> {
        self.validate_target_point(left)?;
        self.validate_target_point(right)?;
        let (TargetPoint::Affine { x: x1, y: y1 }, TargetPoint::Affine { x: x2, y: y2 }) =
            (left, right)
        else {
            return Ok(if left == TargetPoint::Infinity {
                right
            } else {
                left
            });
        };
        let p = self.fingerprint.p;
        if x1 == x2 && add_mod(p, y1, y2) == 0 {
            return Ok(TargetPoint::Infinity);
        }
        let slope = if x1 == x2 {
            let numerator = add_mod(p, mul_mod(p, 3 % p, mul_mod(p, x1, x1)), self.fingerprint.a);
            let denominator = mul_mod(p, 2, y1);
            mul_mod(p, numerator, inv_mod(p, denominator))
        } else {
            let numerator = sub_mod(p, y2, y1);
            let denominator = sub_mod(p, x2, x1);
            mul_mod(p, numerator, inv_mod(p, denominator))
        };
        let x3 = sub_mod(p, sub_mod(p, mul_mod(p, slope, slope), x1), x2);
        let y3 = sub_mod(p, mul_mod(p, slope, sub_mod(p, x1, x3)), y1);
        let result = TargetPoint::Affine { x: x3, y: y3 };
        debug_assert!(self.validate_target_point(result).is_ok());
        Ok(result)
    }

    pub fn target_scalar_mul(
        &self,
        point: TargetPoint,
        scalar: u128,
    ) -> Result<TargetPoint, TransferError> {
        self.validate_target_point(point)?;
        let mut result = TargetPoint::Infinity;
        let mut base = point;
        let mut k = scalar;
        while k != 0 {
            if k & 1 == 1 {
                result = self.target_add(result, base)?;
            }
            k >>= 1;
            if k != 0 {
                base = self.target_add(base, base)?;
            }
        }
        Ok(result)
    }

    pub fn zero(&self) -> TransferClass {
        self.wrap(self.pic.zero(), Provenance::Zero)
    }

    /// The rational point class `[P-P0]`.
    pub fn source_point_class(&self, point: SourcePoint) -> Result<TransferClass, TransferError> {
        self.validate_source_point(point)?;
        Ok(match point {
            SourcePoint::Infinity => self.zero(),
            SourcePoint::Affine { x, v } => self.wrap(
                self.pic.point_class([x, v, 1]),
                Provenance::RationalSourcePoint(point),
            ),
        })
    }

    /// Pull back `[P-O_E]`.  For an affine point `(x,y)`, the canonical
    /// degree-three representative is the fibre `V^2=y, X=x` plus `P0`.
    /// Linear conic conditions are used directly, so the fibre need not split
    /// over `F_p` and the ramified case `y=0` is retained scheme-theoretically.
    pub fn pullback(&self, point: TargetPoint) -> Result<TransferClass, TransferError> {
        self.validate_target_point(point)?;
        let TargetPoint::Affine { x, y } = point else {
            return Ok(self.zero());
        };
        let p = self.fingerprint.p;
        let x2 = mul_mod(p, x, x);
        // Conic order: X^2, X*V, X*Z, V^2, V*Z, Z^2.
        let rows = self.pic.linear_kernel(
            vec![
                vec![1, 0, 0, 0, 0, 0],
                vec![x2, 0, x, y, 0, 1],
                vec![0, x, 0, 0, 1, 0],
            ],
            6,
        );
        if rows.len() != 3 {
            return Err(TransferError::InternalInvariant(
                "pullback conic conditions did not have codimension three",
            ));
        }
        Ok(self.wrap(
            self.pic.class_from_conics(rows),
            Provenance::Pullback(point),
        ))
    }

    pub fn is_valid_for_this_curve(&self, class: &TransferClass) -> bool {
        class.fingerprint == self.fingerprint
    }

    pub fn is_zero(&self, class: &TransferClass) -> Result<bool, TransferError> {
        self.check_class(class)?;
        Ok(self.pic.is_zero(&class.inner))
    }

    pub fn equal(
        &self,
        left: &TransferClass,
        right: &TransferClass,
    ) -> Result<bool, TransferError> {
        self.check_class(left)?;
        self.check_class(right)?;
        Ok(self.pic.eq(&left.inner, &right.inner))
    }

    pub fn add(
        &self,
        left: &TransferClass,
        right: &TransferClass,
    ) -> Result<TransferClass, TransferError> {
        self.check_class(left)?;
        self.check_class(right)?;
        let provenance = match (&left.provenance, &right.provenance) {
            (Provenance::Zero, _) => right.provenance.clone(),
            (_, Provenance::Zero) => left.provenance.clone(),
            (Provenance::Pullback(a), Provenance::Pullback(b)) => {
                Provenance::Pullback(self.target_add(*a, *b)?)
            }
            _ => Provenance::Opaque,
        };
        Ok(self.wrap(self.pic.add(&left.inner, &right.inner), provenance))
    }

    pub fn neg(&self, class: &TransferClass) -> Result<TransferClass, TransferError> {
        self.check_class(class)?;
        let provenance = match class.provenance {
            Provenance::Zero => Provenance::Zero,
            Provenance::Pullback(point) => Provenance::Pullback(self.target_neg(point)?),
            _ => Provenance::Opaque,
        };
        Ok(self.wrap(self.pic.neg(&class.inner), provenance))
    }

    pub fn sub(
        &self,
        left: &TransferClass,
        right: &TransferClass,
    ) -> Result<TransferClass, TransferError> {
        self.check_class(left)?;
        self.check_class(right)?;
        let neg = self.neg(right)?;
        self.add(left, &neg)
    }

    pub fn scalar_mul(
        &self,
        class: &TransferClass,
        scalar: u128,
    ) -> Result<TransferClass, TransferError> {
        self.check_class(class)?;
        let provenance = match class.provenance {
            Provenance::Zero => Provenance::Zero,
            Provenance::Pullback(point) => {
                Provenance::Pullback(self.target_scalar_mul(point, scalar)?)
            }
            _ if scalar == 0 => Provenance::Zero,
            _ if scalar == 1 => class.provenance.clone(),
            _ => Provenance::Opaque,
        };
        Ok(self.wrap(self.pic.mul_scalar(&class.inner, scalar), provenance))
    }

    /// Deck action on every canonical class.  Typical conic spaces are
    /// transported by negating the `X*V` and `V*Z` columns and reduced back to
    /// canonical form; exceptional points are transported directly.
    pub fn deck_class(&self, class: &TransferClass) -> Result<TransferClass, TransferError> {
        self.check_class(class)?;
        let provenance = match class.provenance {
            Provenance::Zero => Provenance::Zero,
            Provenance::Pullback(point) => Provenance::Pullback(point),
            Provenance::RationalSourcePoint(point) => {
                Provenance::RationalSourcePoint(self.deck_source_point(point)?)
            }
            Provenance::Opaque => Provenance::Opaque,
        };
        let p = self.fingerprint.p;
        let inner = match &class.inner {
            PicClass::Exc(point) => {
                let transported =
                    self.pic
                        .normalize_point([point[0], neg_mod(p, point[1]), point[2]]);
                self.pic.exceptional(transported)
            }
            PicClass::Typ(matrix) => {
                let mut rows: Vec<Vec<u32>> = matrix.iter().map(|row| row.to_vec()).collect();
                for row in &mut rows {
                    row[1] = neg_mod(p, row[1]); // X*V
                    row[4] = neg_mod(p, row[4]); // V*Z
                }
                self.pic.class_from_conics(rows)
            }
        };
        Ok(self.wrap(inner, provenance))
    }

    /// `[1]+deck_*`, checked against the exact pullback of the known norm.
    pub fn deck_sum(&self, class: &TransferClass) -> Result<TransferClass, TransferError> {
        self.check_class(class)?;
        let deck = self.deck_class(class)?;
        let actual = self.add(class, &deck)?;
        let expected = match class.provenance {
            Provenance::Zero => Some(self.zero()),
            Provenance::Pullback(point) => Some(self.pullback(self.target_add(point, point)?)?),
            Provenance::RationalSourcePoint(point) => {
                Some(self.pullback(self.map_source_point(point)?)?)
            }
            Provenance::Opaque => None,
        };
        if let Some(expected) = expected {
            if !self.equal(&actual, &expected)? {
                return Err(TransferError::InternalInvariant(
                    "[1]+deck_* disagrees with pullback of the norm",
                ));
            }
            Ok(expected)
        } else {
            Ok(actual)
        }
    }

    pub fn deck_difference(&self, class: &TransferClass) -> Result<TransferClass, TransferError> {
        let deck = self.deck_class(class)?;
        self.sub(class, &deck)
    }

    /// Replay a pushforward only when construction provenance identifies the
    /// represented divisor class exactly.  This is not a decoder for support
    /// in an arbitrary canonical Picard representation: an opaque canonical
    /// class is refused rather than guessed.
    pub fn pushforward_class(&self, class: &TransferClass) -> Result<TargetPoint, TransferError> {
        self.check_class(class)?;
        match class.provenance {
            Provenance::Zero => Ok(TargetPoint::Infinity),
            Provenance::Pullback(point) => self.target_add(point, point),
            Provenance::RationalSourcePoint(point) => self.map_source_point(point),
            Provenance::Opaque => Err(TransferError::Unsupported {
                operation: "pushforward_arbitrary_picard_class",
                reason: "divisor_support_decoder_not_implemented",
            }),
        }
    }

    /// Pull back the supported provenance-replayed pushforward.  This helper
    /// does not provide an independent arbitrary-divisor map oracle.
    pub fn pullback_pushforward(
        &self,
        class: &TransferClass,
    ) -> Result<TransferClass, TransferError> {
        self.pullback(self.pushforward_class(class)?)
    }

    /// Certify the supported exact-order case.  The claimed order must be odd
    /// and within the elliptic Hasse bound.  It is factored exactly by bounded
    /// trial division, then `[r]G=O` and `[r/q]G!=O` are checked for every
    /// distinct prime `q|r`.  The same exact-order checks are replayed after
    /// pullback, together with `pi_* pi^* = [2]`.
    pub fn certify_exact_odd_subgroup(
        &self,
        generator: TargetPoint,
        order: u64,
    ) -> Result<SubgroupCertificate, TransferError> {
        self.validate_target_point(generator)?;
        if generator == TargetPoint::Infinity {
            return Err(TransferError::UnsupportedSubgroupOrder {
                reason: "the generator is the identity",
            });
        }
        if order <= 2 || order.is_multiple_of(2) {
            return Err(TransferError::UnsupportedSubgroupOrder {
                reason: "only nontrivial odd orders are certified",
            });
        }
        if order > hasse_upper_bound(self.fingerprint.p) {
            return Err(TransferError::UnsupportedSubgroupOrder {
                reason: "the claimed order exceeds the elliptic Hasse bound",
            });
        }
        let distinct_prime_factors = factor_distinct(order);
        if self.target_scalar_mul(generator, u128::from(order))? != TargetPoint::Infinity {
            return Err(TransferError::IncorrectSubgroupOrder);
        }
        for &prime in &distinct_prime_factors {
            if self.target_scalar_mul(generator, u128::from(order / prime))?
                == TargetPoint::Infinity
            {
                return Err(TransferError::IncorrectSubgroupOrder);
            }
        }
        let pulled = self.pullback(generator)?;
        let pullback_is_nonzero = !self.is_zero(&pulled)?;
        let pullback_is_annihilated_by_order =
            self.is_zero(&self.scalar_mul(&pulled, u128::from(order))?)?;
        let mut pullback_has_exact_order = pullback_is_nonzero && pullback_is_annihilated_by_order;
        for &prime in &distinct_prime_factors {
            if self.is_zero(&self.scalar_mul(&pulled, u128::from(order / prime))?)? {
                pullback_has_exact_order = false;
            }
        }
        let pushed = self.pushforward_class(&pulled)?;
        let doubled = self.target_add(generator, generator)?;
        // This composition uses the exact target point retained by
        // `Provenance::Pullback`; it is not an independent divisor-support
        // decoder or divisor-map oracle.
        let push_pull_provenance_replay_equals_degree_two = pushed == doubled;
        if !(pullback_is_nonzero
            && pullback_is_annihilated_by_order
            && pullback_has_exact_order
            && push_pull_provenance_replay_equals_degree_two)
        {
            return Err(TransferError::InternalInvariant(
                "odd-order subgroup transfer checks did not all pass",
            ));
        }
        Ok(SubgroupCertificate {
            fingerprint: self.fingerprint,
            order,
            order_is_odd: true,
            distinct_prime_factors,
            factorization_verified: true,
            target_generator_has_exact_order: true,
            pullback_is_nonzero,
            pullback_is_annihilated_by_order,
            pullback_has_exact_order,
            push_pull_provenance_replay_equals_degree_two,
            conclusion: "pullback is injective on this exact odd-order subgroup",
        })
    }

    fn check_class(&self, class: &TransferClass) -> Result<(), TransferError> {
        if class.fingerprint != self.fingerprint {
            return Err(TransferError::CrossCurveClass);
        }
        Ok(())
    }

    fn wrap(&self, inner: PicClass, provenance: Provenance) -> TransferClass {
        let provenance = if self.pic.is_zero(&inner) {
            Provenance::Zero
        } else {
            provenance
        };
        TransferClass {
            fingerprint: self.fingerprint,
            inner,
            provenance,
        }
    }
}

/// Coefficients of `V^4-X^3Z-aXZ^3-bZ^4` in the canonical backend's
/// `mons_of_degree(4)` order, with variables `(X,V,Z)`.
pub fn direct_source_model(p: u32, a: u32, b: u32) -> [u32; 15] {
    if p <= 1 {
        return [0; 15];
    }
    let a = a % p;
    let b = b % p;
    let mut coefficients = [0u32; 15];
    for (index, monomial) in mons_of_degree(4).iter().enumerate() {
        coefficients[index] = match *monomial {
            (0, 4, 0) => 1,
            (3, 0, 1) => neg_mod(p, 1),
            (1, 0, 3) => neg_mod(p, a),
            (0, 0, 4) => neg_mod(p, b),
            _ => 0,
        };
    }
    coefficients
}

fn discriminant_term(p: u32, a: u32, b: u32) -> u32 {
    let a2 = mul_mod(p, a, a);
    let a3 = mul_mod(p, a2, a);
    let b2 = mul_mod(p, b, b);
    add_mod(p, mul_mod(p, 4 % p, a3), mul_mod(p, 27 % p, b2))
}

fn add_mod(p: u32, a: u32, b: u32) -> u32 {
    ((u64::from(a) + u64::from(b)) % u64::from(p)) as u32
}

fn sub_mod(p: u32, a: u32, b: u32) -> u32 {
    if a >= b {
        a - b
    } else {
        (u64::from(a) + u64::from(p) - u64::from(b)) as u32
    }
}

fn neg_mod(p: u32, a: u32) -> u32 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

fn mul_mod(p: u32, a: u32, b: u32) -> u32 {
    (u64::from(a) * u64::from(b) % u64::from(p)) as u32
}

fn pow_mod(p: u32, mut base: u32, mut exponent: u64) -> u32 {
    let mut result = 1u32;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = mul_mod(p, result, base);
        }
        exponent >>= 1;
        if exponent != 0 {
            base = mul_mod(p, base, base);
        }
    }
    result
}

fn inv_mod(p: u32, value: u32) -> u32 {
    debug_assert_ne!(value, 0);
    pow_mod(p, value, u64::from(p - 2))
}

fn hasse_upper_bound(p: u32) -> u64 {
    let p = u64::from(p);
    p + 1 + integer_sqrt(4 * p)
}

fn integer_sqrt(value: u64) -> u64 {
    let mut low = 0u64;
    let mut high = 1u64 << 33;
    while low + 1 < high {
        let middle = low + (high - low) / 2;
        if middle <= value / middle {
            low = middle;
        } else {
            high = middle;
        }
    }
    low
}

fn factor_distinct(mut value: u64) -> Vec<u64> {
    let mut factors = Vec::new();
    let mut divisor = 2u64;
    while divisor <= value / divisor {
        if value.is_multiple_of(divisor) {
            factors.push(divisor);
            while value.is_multiple_of(divisor) {
                value /= divisor;
            }
        }
        divisor = if divisor == 2 { 3 } else { divisor + 2 };
    }
    if value > 1 {
        factors.push(value);
    }
    factors
}

#[cfg(test)]
mod tests {
    use super::*;

    fn f5() -> PlaneQuarticTransfer {
        PlaneQuarticTransfer::new(5, 0, 1).unwrap()
    }

    #[test]
    fn constructs_exact_smooth_genus_three_cover_and_maps_infinity() {
        let transfer = f5();
        let certificate = transfer.certificate();
        assert_eq!(certificate.source_genus, 3);
        assert_eq!(certificate.map_degree, 2);
        assert!(certificate.source_smoothness_verified);
        assert!(certificate.defining_equation_identity_verified);
        assert!(certificate.displayed_tuple_has_basepoint_at_infinity);
        assert!(certificate.infinity_extension_verified_by_local_parameter);
        assert_eq!(certificate.infinity_extension_ramification_index, 2);
        assert_eq!(
            transfer.map_source_point(SourcePoint::Infinity).unwrap(),
            TargetPoint::Infinity
        );
        assert_eq!(transfer.picard().base_point(), [1, 0, 0]);
    }

    #[test]
    fn pullback_handles_split_nonsplit_and_ramified_fibres() {
        let transfer = f5();
        // y=1 splits as v=+-1; y=2 is nonsquare; y=0 is ramified.
        for point in [
            TargetPoint::Affine { x: 0, y: 1 },
            TargetPoint::Affine { x: 2, y: 2 },
            TargetPoint::Affine { x: 4, y: 0 },
        ] {
            transfer.validate_target_point(point).unwrap();
            let pulled = transfer.pullback(point).unwrap();
            assert_eq!(pulled.provenance_kind(), "exact_pullback");
            assert_eq!(
                transfer.pushforward_class(&pulled).unwrap(),
                transfer.target_add(point, point).unwrap()
            );
        }
    }

    #[test]
    fn rational_source_norm_and_deck_identity_are_checked() {
        let transfer = f5();
        let point = SourcePoint::Affine { x: 0, v: 1 };
        let class = transfer.source_point_class(point).unwrap();
        let deck = transfer.deck_class(&class).unwrap();
        let direct_sum = transfer.add(&class, &deck).unwrap();
        let norm = transfer.deck_sum(&class).unwrap();
        assert!(transfer.equal(&direct_sum, &norm).unwrap());
        assert_eq!(
            transfer.pushforward_class(&class).unwrap(),
            TargetPoint::Affine { x: 0, y: 1 }
        );
        assert!(transfer
            .is_zero(
                &transfer
                    .deck_difference(
                        &transfer
                            .pullback(TargetPoint::Affine { x: 0, y: 1 })
                            .unwrap()
                    )
                    .unwrap()
            )
            .unwrap());
    }

    #[test]
    fn deck_transports_nonzero_exceptional_classes() {
        let transfer = f5();
        let exceptional =
            transfer.wrap(transfer.picard().exceptional([0, 1, 1]), Provenance::Opaque);
        assert!(!transfer.is_zero(&exceptional).unwrap());
        let deck = transfer.deck_class(&exceptional).unwrap();
        assert_eq!(deck.key(), transfer.picard().exceptional([0, 4, 1]).key());
        let round_trip = transfer.deck_class(&deck).unwrap();
        assert!(transfer.equal(&exceptional, &round_trip).unwrap());
    }

    #[test]
    fn ramified_shared_support_fibre_obeys_group_law() {
        let transfer = f5();
        let ramified = transfer
            .pullback(TargetPoint::Affine { x: 4, y: 0 })
            .unwrap();
        assert!(transfer
            .equal(&ramified, &transfer.deck_class(&ramified).unwrap())
            .unwrap());
        assert!(transfer
            .is_zero(&transfer.add(&ramified, &ramified).unwrap())
            .unwrap());
    }

    #[test]
    fn canonical_arithmetic_and_cross_curve_binding() {
        let transfer = f5();
        let point = TargetPoint::Affine { x: 0, y: 1 };
        let class = transfer.pullback(point).unwrap();
        let doubled = transfer.add(&class, &class).unwrap();
        assert!(transfer
            .equal(&doubled, &transfer.scalar_mul(&class, 2).unwrap())
            .unwrap());
        assert!(transfer
            .is_zero(
                &transfer
                    .add(&class, &transfer.neg(&class).unwrap())
                    .unwrap()
            )
            .unwrap());

        let other = PlaneQuarticTransfer::new(5, 0, 2).unwrap();
        assert_eq!(other.is_zero(&class), Err(TransferError::CrossCurveClass));
    }

    #[test]
    fn arbitrary_pushforward_is_structured_unsupported() {
        let transfer = f5();
        let a = transfer
            .source_point_class(SourcePoint::Affine { x: 0, v: 1 })
            .unwrap();
        let b = transfer
            .source_point_class(SourcePoint::Affine { x: 0, v: 4 })
            .unwrap();
        let opaque = transfer.add(&a, &b).unwrap();
        assert_eq!(opaque.provenance_kind(), "opaque_canonical_picard_class");
        let twice_deck = transfer
            .deck_class(&transfer.deck_class(&opaque).unwrap())
            .unwrap();
        assert!(transfer.equal(&opaque, &twice_deck).unwrap());
        assert_eq!(
            transfer.pushforward_class(&opaque),
            Err(TransferError::Unsupported {
                operation: "pushforward_arbitrary_picard_class",
                reason: "divisor_support_decoder_not_implemented",
            })
        );
    }

    #[test]
    fn exact_odd_subgroup_certificates_include_composite_order() {
        let transfer = f5();
        // (0,1) has exact order three on y^2=x^3+1 over F_5.
        let certificate = transfer
            .certify_exact_odd_subgroup(TargetPoint::Affine { x: 0, y: 1 }, 3)
            .unwrap();
        assert!(certificate.target_generator_has_exact_order);
        assert!(certificate.pullback_is_nonzero);
        assert!(certificate.pullback_is_annihilated_by_order);
        assert!(certificate.pullback_has_exact_order);
        assert!(certificate.push_pull_provenance_replay_equals_degree_two);

        // (0,1) has exact order nine on y^2=x^3+x+1 over F_5.
        let composite = PlaneQuarticTransfer::new(5, 1, 1).unwrap();
        let certificate = composite
            .certify_exact_odd_subgroup(TargetPoint::Affine { x: 0, y: 1 }, 9)
            .unwrap();
        assert_eq!(certificate.distinct_prime_factors, vec![3]);
        assert!(certificate.factorization_verified);
        assert!(certificate.target_generator_has_exact_order);
        assert!(certificate.pullback_has_exact_order);
    }

    #[test]
    fn exact_odd_subgroup_certificate_rejects_bad_order_claims() {
        let transfer = f5();
        let generator = TargetPoint::Affine { x: 0, y: 1 };
        assert!(matches!(
            transfer.certify_exact_odd_subgroup(generator, 2),
            Err(TransferError::UnsupportedSubgroupOrder { .. })
        ));
        assert!(matches!(
            transfer.certify_exact_odd_subgroup(generator, 11),
            Err(TransferError::UnsupportedSubgroupOrder { .. })
        ));
        assert_eq!(
            transfer.certify_exact_odd_subgroup(generator, 5),
            Err(TransferError::IncorrectSubgroupOrder)
        );
        assert_eq!(
            transfer.certify_exact_odd_subgroup(generator, 9),
            Err(TransferError::IncorrectSubgroupOrder)
        );
    }

    #[test]
    fn rejects_bad_fields_singular_curves_and_invalid_points() {
        assert!(matches!(
            PlaneQuarticTransfer::new(4, 0, 1),
            Err(TransferError::UnsupportedField { .. })
        ));
        assert!(matches!(
            PlaneQuarticTransfer::new(5, 0, 0),
            Err(TransferError::SingularTarget)
        ));
        assert!(matches!(
            PlaneQuarticTransfer::new(5, 5, 1),
            Err(TransferError::NoncanonicalCoefficient)
        ));
        let transfer = f5();
        assert!(matches!(
            transfer.pullback(TargetPoint::Affine { x: 0, y: 2 }),
            Err(TransferError::InvalidTargetPoint)
        ));
        assert_eq!(
            transfer.map_source_point(SourcePoint::Affine { x: 0, v: 0 }),
            Err(TransferError::InvalidSourcePoint)
        );
    }
}
