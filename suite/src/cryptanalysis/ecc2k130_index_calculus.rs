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

/// Return a deterministic cursor slice of Frobenius-orbit representatives
/// whose normal-coordinate Hamming weight is at most five. The zero element
/// is index zero. All other orbits have length 131 because 131 is prime and
/// weights 1..5 are not fixed by a nontrivial cycle rotation.
///
/// Positive cyclic gap compositions give exactly one representative per
/// orbit, so no exponentially large seed table or hash set is required.
pub fn normal_weight_orbit_slice(
    max_weight: usize,
    start: usize,
    limit: usize,
) -> Result<Vec<(usize, BigUint)>, String> {
    if max_weight > 5 || limit == 0 {
        return Err("normal orbit slice requires weight <= 5 and positive limit".into());
    }
    let cycle = normal_frobenius_cycle()?;

    let mut output = Vec::with_capacity(limit.min(4096));
    if start == 0 {
        output.push((0, BigUint::zero()));
        if output.len() == limit {
            return Ok(output);
        }
    }
    let mut ordinal = 1usize;
    for weight in 1..=max_weight {
        let mut gaps = [0u32; 5];
        let completed = visit_positive_gaps(DEGREE, weight, 0, &mut gaps, &mut |gaps| {
            if !canonical_gap_rotation(gaps) {
                return true;
            }
            if ordinal >= start {
                let mut coordinates = BigUint::zero();
                let mut cycle_index = 0usize;
                for &gap in gaps {
                    coordinates.set_bit(cycle[cycle_index] as u64, true);
                    cycle_index += gap as usize;
                }
                debug_assert_eq!(cycle_index, DEGREE as usize);
                output.push((ordinal, coordinates));
            }
            ordinal += 1;
            output.len() < limit
        });
        if !completed {
            break;
        }
    }
    Ok(output)
}

fn weight_two_candidate_coordinates() -> BTreeSet<BigUint> {
    let onb = Onb::new(DEGREE);
    let mut candidates = BTreeSet::new();
    let singleton = BigUint::one();
    candidates.insert(canonical_frobenius_coordinate(&singleton, &onb));
    for tail in 1..DEGREE {
        let coordinate = &singleton | (BigUint::one() << tail);
        candidates.insert(canonical_frobenius_coordinate(&coordinate, &onb));
    }
    candidates
}

fn weight_three_candidate_coordinates() -> BTreeSet<BigUint> {
    let onb = Onb::new(DEGREE);
    let mut candidates = weight_two_candidate_coordinates();
    candidates.insert(BigUint::zero());
    for second in 1..DEGREE {
        for third in second + 1..DEGREE {
            let coordinate =
                BigUint::one() | (BigUint::one() << second) | (BigUint::one() << third);
            candidates.insert(canonical_frobenius_coordinate(&coordinate, &onb));
        }
    }
    candidates
}

/// Exact orbit counts without materializing hundreds of thousands of points.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ProjectedOrbitCensus {
    pub candidate_x_orbits: usize,
    pub signed_orbit_columns: usize,
    pub signed_points: usize,
}

/// Abscissa of `[4]P` from `x(P)` alone on a binary curve with `b != 0`.
/// For `y²+xy=x³+a x²+b`, doubling has `x([2]P)=x²+b/x²`.
/// `None` means `[4]P=O` (the input or intermediate double has x zero).
pub fn cofactor_four_abscissa(
    x: &F2mElement,
    b: &F2mElement,
    irr: &IrreduciblePoly,
) -> Option<F2mElement> {
    let double_x = |value: &F2mElement| {
        let reciprocal = value.flt_inverse(irr)?;
        Some(value.square(irr).add(&b.mul(&reciprocal.square(irr), irr)))
    };
    double_x(&double_x(x)?)
}

/// Census the cofactor-projected weight-at-most-three normal-basis domain.
/// The construction applies `[4]` to each curve lift, then closes every
/// resulting abscissa under Frobenius and counts its rational lifts.
pub fn projected_weight_three_orbit_census(
    curve: &KoblitzCurve,
) -> Result<ProjectedOrbitCensus, String> {
    if curve.n != DEGREE || curve.a != 0 || curve.cofactor != BigUint::from(4u8) {
        return Err("the projected census requires ECC2K-130 with cofactor four".into());
    }
    let conversion = CheckpointBasis::new()?;
    let candidates = weight_three_candidate_coordinates();
    let mut projected_orbits = BTreeMap::new();
    for coordinates in &candidates {
        let x = conversion.from_coordinates(coordinates)?;
        if points_with_x(&curve.curve, &x).is_empty() {
            continue;
        }
        let Some(projected_x) =
            cofactor_four_abscissa(&x, &curve.curve.b, &curve.curve.irreducible)
        else {
            continue;
        };
        let start = projected_x.clone();
        let mut current = projected_x;
        let mut smallest = current.to_biguint();
        let mut orbit_len = 0;
        loop {
            orbit_len += 1;
            current = curve.frobenius_x(&current);
            if current == start {
                break;
            }
            smallest = smallest.min(current.to_biguint());
        }
        if let Some(previous) = projected_orbits.insert(smallest, orbit_len) {
            if previous != orbit_len {
                return Err("inconsistent projected Frobenius orbit length".into());
            }
        }
    }
    let mut signed_points = 0;
    for (representative, orbit_len) in &projected_orbits {
        let x = F2mElement::from_biguint(representative, DEGREE);
        signed_points += orbit_len * points_with_x(&curve.curve, &x).len();
    }
    Ok(ProjectedOrbitCensus {
        candidate_x_orbits: candidates.len(),
        signed_orbit_columns: projected_orbits.len(),
        signed_points,
    })
}

/// Coordinate-input membership for a cofactor-projected low-weight base.
///
/// If `P` lies in the prime subgroup, `[4]^{-1}P` has four curve preimages:
/// one subgroup preimage and its translates by `ker[4] = E(F_2)`. Testing
/// their normal-basis abscissae avoids a table of all projected points.
pub struct ProjectedNormalWeightMembership<'a> {
    curve: &'a KoblitzCurve,
    conversion: CheckpointBasis,
    inverse_four: BigUint,
    kernel_four: Vec<BinaryPoint>,
}

impl<'a> ProjectedNormalWeightMembership<'a> {
    pub fn new(curve: &'a KoblitzCurve) -> Result<Self, String> {
        if curve.n != DEGREE || curve.a != 0 || curve.cofactor != BigUint::from(4u8) {
            return Err("projected low-weight membership requires ECC2K-130".into());
        }
        let four = BigUint::from(4u8);
        let inverse_four = (1u8..=4)
            .map(|k| &curve.subgroup_order * BigUint::from(k) + BigUint::one())
            .find(|candidate| candidate % &four == BigUint::zero())
            .ok_or_else(|| "four has no inverse modulo the subgroup order".to_string())?
            / &four;
        let mut kernel_four = vec![BinaryPoint::Infinity];
        for x in [F2mElement::zero(DEGREE), F2mElement::one(DEGREE)] {
            kernel_four.extend(points_with_x(&curve.curve, &x));
        }
        if kernel_four.len() != 4
            || kernel_four
                .iter()
                .any(|point| curve.mul(point, &four) != BinaryPoint::Infinity)
        {
            return Err("the four rational points do not form ker[4]".into());
        }
        Ok(Self {
            curve,
            conversion: CheckpointBasis::new()?,
            inverse_four,
            kernel_four,
        })
    }

    pub fn contains(&self, point: &BinaryPoint, max_weight: u32) -> Result<bool, String> {
        if *point == BinaryPoint::Infinity {
            return Ok(false);
        }
        if !self.curve.curve.is_on_curve(point)
            || self.curve.mul(point, &self.curve.subgroup_order) != BinaryPoint::Infinity
        {
            return Err("projected-base query must be a prime-subgroup curve point".into());
        }
        let subgroup_preimage = self.curve.mul(point, &self.inverse_four);
        if self.curve.mul(&subgroup_preimage, &self.curve.cofactor) != *point {
            return Err("inverse-cofactor preimage failed verification".into());
        }
        for torsion in &self.kernel_four {
            if let BinaryPoint::Affine { x, .. } = self.curve.add(&subgroup_preimage, torsion) {
                if self.conversion.to_coordinates(&x)?.count_ones() <= max_weight as u64 {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }
}

/// Reconstruct the exact Hamming-weight-two factor base used by the durable
/// fixed workflow, then hand it to the native Rust orbit machinery.
pub fn hamming_weight_two_factor_base(curve: &KoblitzCurve) -> Result<FrobeniusFactorBase, String> {
    if curve.n != DEGREE || curve.a != 0 {
        return Err("the ECC2K-130 Hamming base requires K_0 over GF(2^131)".into());
    }
    let conversion = CheckpointBasis::new()?;
    let mut representatives = Vec::new();
    for coordinates in weight_two_candidate_coordinates() {
        // Odd-order points are doubles, and x(2P) has absolute trace zero.
        if coordinates.count_ones() % 2 == 1 {
            continue;
        }
        let x = conversion.from_coordinates(&coordinates)?;
        let points = points_with_x(&curve.curve, &x);
        let Some(point) = points.first() else {
            continue;
        };
        if curve.mul(point, &curve.subgroup_order) == BinaryPoint::Infinity {
            representatives.push(x);
        }
    }

    let base = build_explicit_frobenius_orbit_factor_base(curve, &representatives)
        .ok_or_else(|| "native ECC2K-130 factor-base construction failed".to_string())?;
    if base.unknowns() != EXPECTED_ORBIT_COLUMNS || base.points.len() != EXPECTED_SIGNED_POINTS {
        return Err(format!(
            "native ECC2K-130 factor base disagrees with the fixed profile: got {} columns and {} points",
            base.unknowns(),
            base.points.len()
        ));
    }
    Ok(base)
}

/// Hamming-weight-`<= max_weight` factor-base survey at ECC2K-130, in the
/// same ONB-coordinate construction as [`hamming_weight_two_factor_base`]
/// (`max_weight == 2` reproduces its 14 orbits / 3,668 signed points).
/// Enumerates coordinate subsets of `{0, ..., 64}`, canonicalises each
/// Frobenius orbit by its minimum coordinate, applies the even-parity
/// (trace-zero) filter, lifts to the curve and keeps subgroup points.
/// Fast ONB Frobenius (m = 131, n = 263, as `Onb::new(DEGREE)`), so no
/// `BigUint` arithmetic is needed for the enumeration.
// Fast ONB helpers for the Hamming-weight survey, mirroring `Onb` with
// m = 131, n = 263 exactly as `Onb::new(DEGREE)`: coordinates are 131-bit
// (u128), internal vectors are 263-bit symmetric vectors in five u64
// limbs. Pinned by a test against the BigUint versions.
fn onb_bit(v: &[u64; 5], j: u32) -> bool {
    (v[(j / 64) as usize] >> (j % 64)) & 1 == 1
}
fn onb_set_bit(v: &mut [u64; 5], j: u32) {
    v[(j / 64) as usize] |= 1u64 << (j % 64);
}
fn onb_normalize(v: [u64; 5]) -> [u64; 5] {
    if onb_bit(&v, 0) {
        [
            v[0] ^ u64::MAX,
            v[1] ^ u64::MAX,
            v[2] ^ u64::MAX,
            v[3] ^ u64::MAX,
            v[4] ^ 0b111,
        ]
    } else {
        v
    }
}
fn coord_bit(c: &[u64; 3], i: u32) -> bool {
    (c[(i / 64) as usize] >> (i % 64)) & 1 == 1
}
fn onb_encode(coords: &[u64; 3]) -> [u64; 5] {
    let mut v = [0u64; 5];
    for i in 0..131u32 {
        if coord_bit(coords, i) {
            onb_set_bit(&mut v, i + 1);
            onb_set_bit(&mut v, 262 - i);
        }
    }
    v
}
fn onb_to_coords(v: [u64; 5]) -> [u64; 3] {
    let v = onb_normalize(v);
    let mut coords = [0u64; 3];
    for i in 0..131u32 {
        if onb_bit(&v, i + 1) {
            coords[(i / 64) as usize] |= 1u64 << (i % 64);
        }
    }
    coords
}
fn onb_frobenius(v: [u64; 5]) -> [u64; 5] {
    let mut r = [0u64; 5];
    for j in 0..263u32 {
        if onb_bit(&v, j) {
            onb_set_bit(&mut r, (2 * j) % 263);
        }
    }
    onb_normalize(r)
}
fn fast_canonical_coordinate(coords: &[u64; 3]) -> [u64; 3] {
    let mut internal = onb_encode(coords);
    let mut best = *coords;
    for _ in 1..263 {
        internal = onb_frobenius(internal);
        let candidate = onb_to_coords(internal);
        // Numeric order on little-endian limbs: compare high limb first.
        if (candidate[2], candidate[1], candidate[0]) < (best[2], best[1], best[0]) {
            best = candidate;
        }
    }
    best
}
fn coord_to_biguint(c: &[u64; 3]) -> BigUint {
    let mut v = BigUint::from(c[2]);
    v <<= 128;
    v += &BigUint::from(c[1]) << 64;
    v += &BigUint::from(c[0]);
    v
}

pub fn hamming_weight_factor_base(
    curve: &KoblitzCurve,
    max_weight: usize,
) -> Result<FrobeniusFactorBase, String> {
    if curve.n != DEGREE || curve.a != 0 {
        return Err("the ECC2K-130 Hamming base requires K_0 over GF(2^131)".into());
    }
    if max_weight == 0 || max_weight > 131 {
        return Err("max_weight must be in 1..=131".into());
    }
    const M: u32 = 131;
    let conversion = CheckpointBasis::new()?;
    let mut seen: BTreeSet<[u64; 3]> = BTreeSet::new();
    let mut representatives: Vec<F2mElement> = Vec::new();
    for w in 1..=max_weight {
        // Combinations of w coordinate indices out of M.
        let mut idx: Vec<u32> = (0..w as u32).collect();
        'comb: loop {
            let mut coords = [0u64; 3];
            for &i in &idx {
                coords[(i / 64) as usize] |= 1u64 << (i % 64);
            }
            let canon = fast_canonical_coordinate(&coords);
            if seen.insert(canon) && canon.iter().map(|w| w.count_ones()).sum::<u32>() % 2 == 0 {
                let x = conversion.from_coordinates(&coord_to_biguint(&canon))?;
                let points = points_with_x(&curve.curve, &x);
                if let Some(point) = points.first() {
                    if curve.mul(point, &curve.subgroup_order) == BinaryPoint::Infinity {
                        representatives.push(x);
                    }
                }
            }
            // Next combination, or stop.
            let mut i = w;
            loop {
                if i == 0 {
                    break;
                }
                i -= 1;
                if idx[i] < M - w as u32 + i as u32 {
                    idx[i] += 1;
                    for j in (i + 1)..w {
                        idx[j] = idx[j - 1] + 1;
                    }
                    break;
                }
                if i == 0 {
                    // Combinations for this weight exhausted: move to
                    // the next weight.
                    break 'comb;
                }
            }
        }
    }
    finish_hamming_base(curve, representatives)
}

fn finish_hamming_base(
    curve: &KoblitzCurve,
    representatives: Vec<F2mElement>,
) -> Result<FrobeniusFactorBase, String> {
    build_explicit_frobenius_orbit_factor_base(curve, &representatives)
        .ok_or_else(|| "native ECC2K-130 Hamming factor-base construction failed".into())
}

/// Weight-two normal-coordinate base with every curve lift projected by `[4]`.
///
/// This differs from [`hamming_weight_two_factor_base`], which retains only
/// lifts already in the prime subgroup. Projection changes their abscissae:
/// the resulting nonlinear, Frobenius-closed domain must be materialized as
/// explicit orbit representatives. It does not have a low-weight membership
/// predicate on the projected abscissae; [`ProjectedNormalWeightMembership`]
/// instead tests the four preimages under `[4]`.
pub fn projected_hamming_weight_two_factor_base(
    curve: &KoblitzCurve,
) -> Result<FrobeniusFactorBase, String> {
    if curve.n != DEGREE || curve.a != 0 || curve.cofactor != BigUint::from(4u8) {
        return Err("the projected ECC2K-130 base requires K_0 with cofactor four".into());
    }
    let conversion = CheckpointBasis::new()?;
    let mut projected_x = BTreeSet::new();
    for coordinates in weight_two_candidate_coordinates() {
        let x = conversion.from_coordinates(&coordinates)?;
        if !points_with_x(&curve.curve, &x).is_empty() {
            if let Some(projected) =
                cofactor_four_abscissa(&x, &curve.curve.b, &curve.curve.irreducible)
            {
                projected_x.insert(projected.to_biguint());
            }
        }
    }
    let representatives: Vec<_> = projected_x
        .into_iter()
        .map(|x| F2mElement::from_biguint(&x, DEGREE))
        .collect();
    let base = build_explicit_frobenius_orbit_factor_base(curve, &representatives)
        .ok_or_else(|| "native projected factor-base construction failed".to_string())?;
    if base.unknowns() != PROJECTED_WEIGHT_TWO_ORBIT_COLUMNS
        || base.points.len() != PROJECTED_WEIGHT_TWO_SIGNED_POINTS
    {
        return Err(format!(
            "projected factor base disagrees with the independent reference: got {} columns and {} points",
            base.unknowns(),
            base.points.len()
        ));
    }
    Ok(base)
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
    #[test]
    fn hamming_weight_survey_two_matches_fixed_profile() {
        let curve = curve().unwrap();
        let base = hamming_weight_factor_base(&curve, 2).expect("weight-2 survey base");
        assert_eq!(base.unknowns(), EXPECTED_ORBIT_COLUMNS);
        assert_eq!(base.points.len(), EXPECTED_SIGNED_POINTS);
    }

    /// Headroom measurement (2026-12-21): every subgroup point is a double
    /// (odd-order group), and x(2P) has absolute trace 0, so every
    /// factor-base x-coordinate must have even Hamming weight in the
    /// type-II ONB (trace = parity). Hence Hamming-weight-3 bases are
    /// empty by parity and HW-4 is the next rung above HW-2. Also samples
    /// canonical HW-4 representatives and measures the subgroup-acceptance
    /// rate, which sizes B for the HW-4 rung.
    #[test]
    fn headroom_hw_parity_and_hw4_acceptance() {
        use std::collections::BTreeSet;
        let (curve, _target, base) = validated_profile().expect("exact ECC2K-130 profile");
        let basis = CheckpointBasis::new().expect("basis");
        let mut odd = 0usize;
        for p in &base.points {
            if let BinaryPoint::Affine { x, .. } = p {
                if basis.to_coordinates(x).unwrap().count_ones() % 2 == 1 {
                    odd += 1;
                }
            }
        }
        assert_eq!(odd, 0, "subgroup points must have even-HW x in the ONB");

        // Sample canonical HW-w representatives: random w-subsets of
        // {0..131}, reduced under Frobenius rotation, deduped. Measures
        // the on-curve and subgroup-acceptance rates that size B for
        // each rung (HW-4 was sampled before; HW-6 is the only rung
        // whose cost model crosses below rho, so its extrapolation
        // from HW-4 rates must be checked, not assumed).
        let onb = Onb::new(DEGREE);
        let conversion = CheckpointBasis::new().expect("basis");
        let sample = |weight: usize, target_reps: usize| -> (usize, usize, usize) {
            let mut seen = BTreeSet::new();
            let mut reps: Vec<BigUint> = Vec::new();
            let mut state: u64 =
                0x9E3779B97F4A7C15 ^ (weight as u64).wrapping_mul(0xD1B54A32D192ED03);
            let mut next = || {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                state
            };
            while reps.len() < target_reps {
                let mut bits: Vec<u32> = (0..weight)
                    .map(|_| (next() % u64::from(DEGREE)) as u32)
                    .collect();
                bits.sort_unstable();
                if bits.iter().collect::<BTreeSet<_>>().len() < weight {
                    continue;
                }
                let mut coord = BigUint::zero();
                for &b in &bits {
                    coord.set_bit(u64::from(b), true);
                }
                let canon = canonical_frobenius_coordinate(&coord, &onb);
                if seen.insert(canon.clone()) {
                    reps.push(canon);
                }
            }
            let (mut accepted, mut on_curve) = (0usize, 0usize);
            for coord in &reps {
                let Ok(x) = conversion.from_coordinates(coord) else {
                    continue;
                };
                let pts = points_with_x(&curve.curve, &x);
                if pts.is_empty() {
                    continue;
                }
                on_curve += 1;
                if curve.mul(&pts[0], &curve.subgroup_order) == BinaryPoint::Infinity {
                    accepted += 1;
                }
            }
            (reps.len(), on_curve, accepted)
        };
        for weight in [4usize, 6] {
            let (reps, on_curve, accepted) = sample(weight, 2000);
            println!(
                "HW{weight} sample: reps={reps} on_curve={on_curve} ({:.4} of reps) subgroup_accepted={accepted} ({:.4} of on-curve)",
                on_curve as f64 / reps as f64,
                accepted as f64 / on_curve.max(1) as f64
            );
            assert!(accepted > 0 && accepted < on_curve);
        }
    }

    #[test]
    fn exact_curve_target_and_factor_base_validate_natively() {
        let (curve, target, base) = validated_profile().expect("exact ECC2K-130 profile");
        assert_eq!(
            curve.group_order,
            &curve.subgroup_order * BigUint::from(4u8)
        );
        assert_eq!(
            curve.mul(&target, &curve.subgroup_order),
            BinaryPoint::Infinity
        );
        assert_eq!(base.unknowns(), EXPECTED_ORBIT_COLUMNS);
        assert_eq!(base.points.len(), EXPECTED_SIGNED_POINTS);
    }

    #[test]
    fn projected_weight_two_base_matches_independent_reference() {
        let curve = curve().unwrap();
        let base = projected_hamming_weight_two_factor_base(&curve).unwrap();
        assert_eq!(base.unknowns(), PROJECTED_WEIGHT_TWO_ORBIT_COLUMNS);
        assert_eq!(base.points.len(), PROJECTED_WEIGHT_TWO_SIGNED_POINTS);
        assert!(base.signed_orbits.iter().all(|orbit| {
            curve.mul(&base.points[orbit[0]], &curve.subgroup_order) == BinaryPoint::Infinity
        }));
    }

    #[test]
    fn cofactor_four_abscissa_matches_exact_group_doubling() {
        let curve = curve().unwrap();
        let conversion = CheckpointBasis::new().unwrap();
        for coordinates in weight_two_candidate_coordinates() {
            let x = conversion.from_coordinates(&coordinates).unwrap();
            for point in points_with_x(&curve.curve, &x) {
                let expected = match curve.mul(&point, &curve.cofactor) {
                    BinaryPoint::Infinity => None,
                    BinaryPoint::Affine { x, .. } => Some(x),
                };
                assert_eq!(
                    cofactor_four_abscissa(&x, &curve.curve.b, &curve.curve.irreducible),
                    expected
                );
            }
        }
    }

    #[test]
    fn projected_weight_three_census_matches_independent_reference() {
        let curve = curve().unwrap();
        let census = projected_weight_three_orbit_census(&curve).unwrap();
        assert_eq!(census.candidate_x_orbits, 2_862);
        assert_eq!(
            census.signed_orbit_columns,
            PROJECTED_WEIGHT_THREE_ORBIT_COLUMNS
        );
        assert_eq!(census.signed_points, PROJECTED_WEIGHT_THREE_SIGNED_POINTS);
    }

    #[test]
    fn projected_low_weight_membership_matches_materialized_orbits() {
        let curve = curve().unwrap();
        let membership = ProjectedNormalWeightMembership::new(&curve).unwrap();
        let base = projected_hamming_weight_two_factor_base(&curve).unwrap();
        for orbit in &base.signed_orbits {
            assert!(membership.contains(&base.points[orbit[0]], 2).unwrap());
        }
        let public_target = target(&curve).unwrap();
        assert!(!membership.contains(&public_target, 2).unwrap());
        assert!(!membership.contains(&public_target, 3).unwrap());

        let conversion = CheckpointBasis::new().unwrap();
        let mut projected = None;
        'seed: for second in 1..DEGREE {
            for third in second + 1..DEGREE {
                let coordinate =
                    BigUint::one() | (BigUint::one() << second) | (BigUint::one() << third);
                let x = conversion.from_coordinates(&coordinate).unwrap();
                if let Some(seed) = points_with_x(&curve.curve, &x).first() {
                    let candidate = curve.mul(seed, &curve.cofactor);
                    if candidate != BinaryPoint::Infinity {
                        projected = Some(candidate);
                        break 'seed;
                    }
                }
            }
        }
        let projected = projected.unwrap();
        assert!(membership.contains(&projected, 3).unwrap());
    }

    #[test]
    fn exact_field_invariant_factor_degrees_and_small_base() {
        use crate::cryptanalysis::koblitz_index_calculus::{
            build_frobenius_factor_base_from_divisor, invariant_factors, order_of_2_mod_n,
            subspace_basis_for_factors,
        };

        let curve = curve().unwrap();
        assert_eq!(order_of_2_mod_n(DEGREE), Some(130));
        let factors = invariant_factors(&curve);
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
