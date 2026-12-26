//! Native exact-parameter plumbing for the Certicom ECC2K-130 index-calculus
//! pipeline.
//!
//! The general Koblitz implementation constructs toy curves by searching for
//! a field polynomial and factoring the group order, which deliberately stops
//! below degree 64. ECC2K-130 already publishes every one of those values.
//! This module imports them without truncation, verifies the public generator
//! and target, and reconstructs the fixed workflow's Hamming-weight-two normal
//! basis factor base as native [`F2mElement`] values.

use std::collections::{BTreeMap, BTreeSet};

use num_bigint::BigUint;
use num_traits::{One, Zero};

use crate::binary_ecc::{BinaryPoint, F2mElement, IrreduciblePoly};
use crate::cryptanalysis::koblitz_index_calculus::{
    build_explicit_frobenius_orbit_factor_base, points_with_x, FrobeniusFactorBase, KoblitzCurve,
};

pub const DEGREE: u32 = 131;
pub const EXPECTED_ORBIT_COLUMNS: usize = 14;
pub const EXPECTED_SIGNED_POINTS: usize = 3_668;
pub const PROJECTED_WEIGHT_TWO_ORBIT_COLUMNS: usize = 32;
pub const PROJECTED_WEIGHT_TWO_SIGNED_POINTS: usize = 8_384;
pub const PROJECTED_WEIGHT_THREE_ORBIT_COLUMNS: usize = 1_392;
pub const PROJECTED_WEIGHT_THREE_SIGNED_POINTS: usize = 364_704;

const SUBGROUP_ORDER_DECIMAL: &str = "680564733841876926932320129493409985129";
const GENERATOR_X: &str = "051C99BFA6F18DE467C80C23B98C7994AA";
const GENERATOR_Y: &str = "042EA2D112ECEC71FCF7E000D7EFC978BD";
const TARGET_X: &str = "06C997F3E7F2C66A4A5D2FDA13756A37B1";
const TARGET_Y: &str = "04A38D11829D32D347BD0C0F584D546E9A";
// Image of the public polynomial generator in the permuted type-II ONB.
const PUBLIC_POLYNOMIAL_ROOT_ONB: &str = "55bced9c666b0fe76e49ce3445ba9eee7";

fn parse_decimal(value: &str) -> Result<BigUint, String> {
    BigUint::parse_bytes(value.as_bytes(), 10).ok_or_else(|| "invalid decimal constant".into())
}

fn parse_hex(value: &str) -> Result<BigUint, String> {
    BigUint::parse_bytes(value.as_bytes(), 16).ok_or_else(|| "invalid hexadecimal constant".into())
}

fn affine(x: &str, y: &str) -> Result<BinaryPoint, String> {
    Ok(BinaryPoint::Affine {
        x: F2mElement::from_biguint(&parse_hex(x)?, DEGREE),
        y: F2mElement::from_biguint(&parse_hex(y)?, DEGREE),
    })
}

/// The exact challenge curve and published subgroup generator.
pub fn curve() -> Result<KoblitzCurve, String> {
    KoblitzCurve::from_exact_parameters(
        0,
        DEGREE,
        IrreduciblePoly {
            degree: DEGREE,
            // x^131 + x^13 + x^2 + x + 1.
            low_terms: vec![0, 1, 2, 13],
        },
        affine(GENERATOR_X, GENERATOR_Y)?,
        parse_decimal(SUBGROUP_ORDER_DECIMAL)?,
        BigUint::from(4u8),
    )
}

/// The exact published target, accepted only after curve and subgroup checks.
pub fn target(curve: &KoblitzCurve) -> Result<BinaryPoint, String> {
    let target = affine(TARGET_X, TARGET_Y)?;
    if !curve.curve.is_on_curve(&target) {
        return Err("ECC2K-130 target is not on the declared curve".into());
    }
    if curve.mul(&target, &curve.subgroup_order) != BinaryPoint::Infinity {
        return Err("ECC2K-130 target is outside the declared prime subgroup".into());
    }
    Ok(target)
}

/// Type-II optimal-normal-basis arithmetic used only to reconstruct the
/// published polynomial/normal-basis isomorphism. Elements are symmetric
/// vectors modulo the all-ones vector, exactly as in the fixed Python engine.
struct Onb {
    m: u32,
    n: u32,
    mask: BigUint,
}

impl Onb {
    fn new(m: u32) -> Self {
        let n = 2 * m + 1;
        Self {
            m,
            n,
            mask: (BigUint::one() << n) - BigUint::one(),
        }
    }

    fn normalize(&self, mut value: BigUint) -> BigUint {
        if value.bit(0) {
            value ^= &self.mask;
        }
        value
    }

    fn encode_coords(&self, coordinates: &BigUint) -> BigUint {
        let mut value = BigUint::zero();
        for i in 1..=self.m {
            if coordinates.bit(u64::from(i - 1)) {
                value.set_bit(u64::from(i), true);
                value.set_bit(u64::from(self.n - i), true);
            }
        }
        value
    }

    fn to_coords(&self, value: &BigUint) -> BigUint {
        let value = self.normalize(value.clone());
        let mut coordinates = BigUint::zero();
        for i in 1..=self.m {
            if value.bit(u64::from(i)) {
                coordinates.set_bit(u64::from(i - 1), true);
            }
        }
        coordinates
    }

    fn rotate(&self, value: &BigUint, amount: u32) -> BigUint {
        let amount = amount % self.n;
        if amount == 0 {
            return value.clone();
        }
        ((value << amount) | (value >> (self.n - amount))) & &self.mask
    }

    fn mul(&self, left: &BigUint, right: &BigUint) -> BigUint {
        let mut result = BigUint::zero();
        let mut bits = right.clone();
        let mut position = 0u32;
        while !bits.is_zero() {
            if bits.bit(0) {
                result ^= self.rotate(left, position);
            }
            bits >>= 1u8;
            position += 1;
        }
        self.normalize(result)
    }

    fn frobenius(&self, value: &BigUint) -> BigUint {
        let mut result = BigUint::zero();
        for i in 0..self.n {
            if value.bit(u64::from(i)) {
                result.set_bit(u64::from((2 * i) % self.n), true);
            }
        }
        self.normalize(result)
    }

    fn one(&self) -> BigUint {
        self.encode_coords(&((BigUint::one() << self.m) - BigUint::one()))
    }
}

fn highest_bit(value: &BigUint) -> Option<usize> {
    (!value.is_zero()).then(|| value.bits() as usize - 1)
}

/// Inverse of the public polynomial-basis -> ONB linear map.
/// Conversion between the public polynomial basis and the normal-basis
/// representation used in fixed campaign checkpoints.
pub struct CheckpointBasis {
    pivots: Vec<Option<(BigUint, BigUint)>>,
    polynomial_images: Vec<BigUint>,
}

impl CheckpointBasis {
    pub fn new() -> Result<Self, String> {
        let onb = Onb::new(DEGREE);
        let root = onb.encode_coords(&parse_hex(PUBLIC_POLYNOMIAL_ROOT_ONB)?);
        let mut power = onb.one();
        let mut pivots = vec![None; DEGREE as usize];
        let mut polynomial_images = Vec::with_capacity(DEGREE as usize);
        for polynomial_bit in 0..DEGREE {
            let mut vector = onb.to_coords(&power);
            polynomial_images.push(vector.clone());
            let mut tag = BigUint::one() << polynomial_bit;
            loop {
                let Some(pivot) = highest_bit(&vector) else {
                    return Err("public polynomial/ONB conversion is singular".into());
                };
                if let Some((basis, basis_tag)) = &pivots[pivot] {
                    vector ^= basis;
                    tag ^= basis_tag;
                } else {
                    pivots[pivot] = Some((vector, tag));
                    break;
                }
            }
            power = onb.mul(&power, &root);
        }
        if pivots.iter().any(Option::is_none) {
            return Err("public polynomial/ONB conversion does not have full rank".into());
        }
        Ok(Self {
            pivots,
            polynomial_images,
        })
    }

    /// Convert a checkpoint coordinate to the public polynomial basis.
    pub fn from_coordinates(&self, coordinates: &BigUint) -> Result<F2mElement, String> {
        if coordinates.bits() > u64::from(DEGREE) {
            return Err("normal-basis coordinate exceeds the field degree".into());
        }
        let mut vector = coordinates.clone();
        let mut polynomial = BigUint::zero();
        while let Some(pivot) = highest_bit(&vector) {
            let Some((basis, tag)) = &self.pivots[pivot] else {
                return Err("normal-basis coordinate is outside the conversion image".into());
            };
            vector ^= basis;
            polynomial ^= tag;
        }
        Ok(F2mElement::from_biguint(&polynomial, DEGREE))
    }

    /// Convert a polynomial-basis element to the checkpoint coordinate.
    pub fn to_coordinates(&self, value: &F2mElement) -> Result<BigUint, String> {
        let polynomial = value.to_biguint();
        if polynomial.bits() > u64::from(DEGREE) {
            return Err("polynomial coordinate exceeds the field degree".into());
        }
        let mut coordinate = BigUint::zero();
        for (bit, image) in self.polynomial_images.iter().enumerate() {
            if polynomial.bit(bit as u64) {
                coordinate ^= image;
            }
        }
        Ok(coordinate)
    }

    /// Format a point exactly as the fixed campaign stores pair-sum keys.
    pub fn point_key(&self, point: &BinaryPoint) -> Result<String, String> {
        match point {
            BinaryPoint::Infinity => Ok("identity".into()),
            BinaryPoint::Affine { x, y } => {
                let onb = Onb::new(DEGREE);
                let x = onb.encode_coords(&self.to_coordinates(x)?);
                let y = onb.encode_coords(&self.to_coordinates(y)?);
                Ok(format!("{x:x}:{y:x}"))
            }
        }
    }
}

fn canonical_frobenius_coordinate(coordinates: &BigUint, onb: &Onb) -> BigUint {
    let mut internal = onb.encode_coords(coordinates);
    let mut best = coordinates.clone();
    for _ in 1..DEGREE {
        internal = onb.frobenius(&internal);
        let candidate = onb.to_coords(&internal);
        if candidate < best {
            best = candidate;
        }
    }
    best
}

/// A stable normal-coordinate key for one projected abscissa's Frobenius
/// orbit. Equal keys can be deduplicated across independently written census
/// shards without materializing the base's signed points.
pub fn projected_normal_orbit_key(
    conversion: &CheckpointBasis,
    projected_x: &F2mElement,
) -> Result<BigUint, String> {
    Ok(canonical_frobenius_coordinate(
        &conversion.to_coordinates(projected_x)?,
        &Onb::new(DEGREE),
    ))
}

/// Abscissa of `P + Frobenius(P)` on K0: `y² + xy = x³ + 1`.
/// For any rational point with nonzero x, the binary addition law simplifies
/// to `x(P + Frobenius(P)) = x + 1/x`. Negating P negates the sum and leaves
/// its abscissa unchanged. In the prime subgroup this point is
/// `[1 + lambda]P`, so it reuses P's signed Frobenius log column.
pub fn adjacent_frobenius_sum_x(
    x: &F2mElement,
    curve: &KoblitzCurve,
) -> Result<F2mElement, String> {
    if curve.n != DEGREE || curve.a != 0 || curve.curve.b != F2mElement::one(DEGREE) {
        return Err("adjacent Frobenius formula requires ECC2K-130 K0".into());
    }
    let inverse = x
        .flt_inverse(&curve.curve.irreducible)
        .ok_or("adjacent Frobenius formula requires nonzero x")?;
    Ok(x.add(&inverse))
}

/// Visit all positive compositions of `total` into `parts` entries, stopping
/// when `visit` returns false. The gap tuple describes positions on the
/// 131-cycle of normal-coordinate Frobenius rather than field elements.
fn visit_positive_gaps<F: FnMut(&[u32]) -> bool>(
    total: u32,
    parts: usize,
    depth: usize,
    gaps: &mut [u32; 5],
    visit: &mut F,
) -> bool {
    if depth + 1 == parts {
        gaps[depth] = total;
        return visit(&gaps[..parts]);
    }
    for gap in 1..=total - (parts - depth - 1) as u32 {
        gaps[depth] = gap;
        if !visit_positive_gaps(total - gap, parts, depth + 1, gaps, visit) {
            return false;
        }
    }
    true
}

fn canonical_gap_rotation(gaps: &[u32]) -> bool {
    (1..gaps.len()).all(|shift| {
        (0..gaps.len())
            .map(|i| gaps[(i + shift) % gaps.len()])
            .cmp(gaps.iter().copied())
            != std::cmp::Ordering::Less
    })
}

/// The 131 normal-coordinate bit positions in Frobenius order.
pub fn normal_frobenius_cycle() -> Result<[usize; DEGREE as usize], String> {
    let onb = Onb::new(DEGREE);
    let mut permutation = [0usize; DEGREE as usize];
    for (bit, slot) in permutation.iter_mut().enumerate() {
        let basis = BigUint::one() << bit;
        let image = onb.to_coords(&onb.frobenius(&onb.encode_coords(&basis)));
        if image.count_ones() != 1 {
            return Err("normal-coordinate Frobenius is not a permutation".into());
        }
        *slot = image.bits() as usize - 1;
    }
    let mut cycle = [0usize; DEGREE as usize];
    let mut seen = [false; DEGREE as usize];
    let mut bit = 0usize;
    for slot in &mut cycle {
        if seen[bit] {
            return Err("normal-coordinate Frobenius cycle closed early".into());
        }
        seen[bit] = true;
        *slot = bit;
        bit = permutation[bit];
    }
    if bit != 0 {
        return Err("normal-coordinate Frobenius cycle did not close".into());
    }
    Ok(cycle)
}

/// Construct and cross-check every public mathematical input needed by the
/// native relation pipeline.
pub fn validated_profile() -> Result<(KoblitzCurve, BinaryPoint, FrobeniusFactorBase), String> {
    let curve = curve()?;
    let target = target(&curve)?;
    let factor_base = hamming_weight_two_factor_base(&curve)?;
    Ok((curve, target, factor_base))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gap_necklace_orbits_match_weight_three_reference_and_resume() {
        let all = normal_weight_orbit_slice(3, 0, 3_000).unwrap();
        assert_eq!(all.len(), 2_862);
        assert_eq!(all[0], (0, BigUint::zero()));
        let onb = Onb::new(DEGREE);
        let actual: BTreeSet<BigUint> = all
            .iter()
            .map(|(_, coordinates)| canonical_frobenius_coordinate(coordinates, &onb))
            .collect();
        assert_eq!(actual, weight_three_candidate_coordinates());
        let first = normal_weight_orbit_slice(3, 0, 7).unwrap();
        let second = normal_weight_orbit_slice(3, 7, 7).unwrap();
        let combined: Vec<_> = first.into_iter().chain(second).collect();
        assert_eq!(combined, all[..14]);

        let curve = curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let BinaryPoint::Affine { x, .. } = curve.generator() else {
            unreachable!()
        };
        assert_eq!(
            projected_normal_orbit_key(&basis, x).unwrap(),
            projected_normal_orbit_key(&basis, &curve.frobenius_x(x)).unwrap()
        );
    }

    #[test]
    fn adjacent_frobenius_abscissa_matches_exact_group_law() {
        let curve = curve().unwrap();
        let basis = CheckpointBasis::new().unwrap();
        let coefficient = (&curve.lambda + BigUint::one()) % &curve.subgroup_order;
        for point in [curve.generator().clone(), target(&curve).unwrap()] {
            let BinaryPoint::Affine { x, .. } = &point else {
                unreachable!()
            };
            let direct = curve.add(&point, &curve.frobenius(&point));
            assert_eq!(direct, curve.mul(&point, &coefficient));
            let BinaryPoint::Affine { x: direct_x, .. } = direct else {
                panic!("nonzero subgroup image expected")
            };
            assert_eq!(adjacent_frobenius_sum_x(x, &curve).unwrap(), direct_x);
        }
        for (_, seed) in normal_weight_orbit_slice(2, 0, 64).unwrap() {
            let x = basis.from_coordinates(&seed).unwrap();
            let Some(point) = points_with_x(&curve.curve, &x).into_iter().next() else {
                continue;
            };
            let projected = curve.mul(&point, &BigUint::from(4u8));
            let BinaryPoint::Affine { x, .. } = &projected else {
                continue;
            };
            let BinaryPoint::Affine { x: direct_x, .. } =
                curve.add(&projected, &curve.frobenius(&projected))
            else {
                panic!("nonzero projected image expected")
            };
            assert_eq!(adjacent_frobenius_sum_x(x, &curve).unwrap(), direct_x);
        }
        let one = F2mElement::one(DEGREE);
        assert!(adjacent_frobenius_sum_x(&one, &curve).unwrap().is_zero());
        assert!(adjacent_frobenius_sum_x(&F2mElement::zero(DEGREE), &curve).is_err());
    }

    #[test]
    fn checkpoint_basis_roundtrips_and_matches_public_point_keys() {
        let basis = CheckpointBasis::new().expect("checkpoint basis");
        for bit in 0..DEGREE {
            let coordinate = BigUint::one() << bit;
            let polynomial = basis.from_coordinates(&coordinate).unwrap();
            assert_eq!(basis.to_coordinates(&polynomial).unwrap(), coordinate);
        }
        assert!(basis.from_coordinates(&(BigUint::one() << DEGREE)).is_err());
        assert_eq!(basis.point_key(&BinaryPoint::Infinity).unwrap(), "identity");

        // Point keys independently exported by the existing fixed campaign engine.
        let curve = curve().unwrap();
        assert_eq!(
            basis.point_key(curve.generator()).unwrap(),
            concat!(
                "7ce48652584f03e0edbf74b3b225cdd9db9bb3a44dcd2efdb707c0f21a4a61273e:",
                "466587ee8eecdd41227ac3980d5c15f97e9fa83ab019c35e4482bb377177e1a662"
            )
        );
        assert_eq!(
            basis.point_key(&target(&curve).unwrap()).unwrap(),
            concat!(
                "14b913dc9e57c7dc009212af6ea644114288226576f54849003be3ea793bc89d28:",
                "7e8b8901e14298c4300d3c82cf7d5010080abef3413cb00c231942878091d17e0"
            )
        );
    }

    #[test]
    fn exact_curve_target_and_factor_base_validate_natively() {
        let (curve, target, base) = validated_profile().expect("exact ECC2K-130 profile");
        assert_eq!(
            factors.iter().map(|f| f.degree()).collect::<Vec<_>>(),
            vec![Some(1), Some(130)]
        );
        let small = build_frobenius_factor_base_from_divisor(&curve, &[0]).unwrap();
        assert_eq!(small.ell, 1);
        assert_eq!(small.subspace.len(), 2);
        assert!(small
            .subspace
            .iter()
            .all(|x| x.square(&curve.curve.irreducible) == *x));
        assert!(small
            .points
            .iter()
            .all(|point| { curve.mul(point, &curve.subgroup_order) != BinaryPoint::Infinity }));

        let (trace_kernel, _) = subspace_basis_for_factors(&curve, &[1]).unwrap();
        assert_eq!(trace_kernel.len(), 130);
        for x in trace_kernel {
            let mut trace = F2mElement::zero(DEGREE);
            let mut conjugate = x;
            for _ in 0..DEGREE {
                trace = trace.add(&conjugate);
                conjugate = conjugate.square(&curve.curve.irreducible);
            }
            assert!(trace.is_zero());
        }
    }
}
