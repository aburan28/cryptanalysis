//! Prime-field coordinate forms used by mixed point addition in Shor resource
//! estimates. See Huang et al., arXiv:2502.12441v1, §§2–4.
//!
//! Coordinates are bounded to 521 bits, including 256-bit curves and the
//! Mersenne prime 2^521-1. Arithmetic is a classical reference implementation
//! backed by `BigUint`, not a constant-time or reversible quantum circuit.
//! Projective representatives are not unique: a quantum point register needs
//! a history-independent encoding before these formulas can be used in Shor's
//! interference step. The paper assumes such an encoding for its projective
//! resource estimates and does not supply one for prime fields.

use num_bigint::BigUint;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CoordinateError {
    InvalidField,
    SingularCurve,
    InvalidPoint,
    NonCanonicalCoordinate,
    CoordinateTooWide,
}

/// A canonical nonnegative integer of at most 521 bits. The nine little-endian
/// limbs make point types inexpensive to copy while field operations use
/// `BigUint` to avoid overflow at the 521-bit boundary.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct FieldInt([u64; 9]);

impl FieldInt {
    pub fn from_biguint(value: &BigUint) -> Result<Self, CoordinateError> {
        if value.bits() > 521 {
            return Err(CoordinateError::CoordinateTooWide);
        }
        let mut limbs = [0u64; 9];
        for (dst, src) in limbs.iter_mut().zip(value.to_u64_digits()) {
            *dst = src;
        }
        Ok(Self(limbs))
    }

    pub fn from_hex(hex: &str) -> Result<Self, CoordinateError> {
        let value = BigUint::parse_bytes(hex.trim_start_matches("0x").as_bytes(), 16)
            .ok_or(CoordinateError::NonCanonicalCoordinate)?;
        Self::from_biguint(&value)
    }

    pub fn to_biguint(self) -> BigUint {
        self.0
            .iter()
            .rev()
            .fold(BigUint::from(0u8), |acc, limb| (acc << 64) + *limb)
    }
}

impl From<u64> for FieldInt {
    fn from(value: u64) -> Self {
        let mut limbs = [0u64; 9];
        limbs[0] = value;
        Self(limbs)
    }
}

impl From<[u64; 4]> for FieldInt {
    /// Import a 256-bit unsigned integer as four little-endian limbs.
    fn from(value: [u64; 4]) -> Self {
        let mut limbs = [0u64; 9];
        limbs[..4].copy_from_slice(&value);
        Self(limbs)
    }
}

impl From<[u64; 8]> for FieldInt {
    /// Import a 512-bit unsigned integer as eight little-endian limbs.
    fn from(value: [u64; 8]) -> Self {
        let mut limbs = [0u64; 9];
        limbs[..8].copy_from_slice(&value);
        Self(limbs)
    }
}

impl PartialEq<u64> for FieldInt {
    fn eq(&self, other: &u64) -> bool {
        *self == Self::from(*other)
    }
}

/// Prime modulus up to 521 bits. Moduli above 64 bits pass a fixed-base
/// probable-prime screen; callers must use independently established primes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PrimeField(pub FieldInt);

impl PrimeField {
    pub fn new(p: impl Into<FieldInt>) -> Result<Self, CoordinateError> {
        let p = p.into();
        if !is_probable_prime(&p.to_biguint()) {
            return Err(CoordinateError::InvalidField);
        }
        Ok(Self(p))
    }

    fn add(self, a: impl Into<FieldInt>, b: impl Into<FieldInt>) -> FieldInt {
        let p = self.0.to_biguint();
        FieldInt::from_biguint(&((a.into().to_biguint() + b.into().to_biguint()) % p)).unwrap()
    }

    fn sub(self, a: impl Into<FieldInt>, b: impl Into<FieldInt>) -> FieldInt {
        let p = self.0.to_biguint();
        FieldInt::from_biguint(&((a.into().to_biguint() + &p - b.into().to_biguint()) % p)).unwrap()
    }

    fn mul(self, a: impl Into<FieldInt>, b: impl Into<FieldInt>) -> FieldInt {
        let p = self.0.to_biguint();
        FieldInt::from_biguint(&((a.into().to_biguint() * b.into().to_biguint()) % p)).unwrap()
    }

    fn valid(self, values: &[FieldInt]) -> bool {
        let p = self.0.to_biguint();
        values.iter().all(|v| v.to_biguint() < p)
    }
}

fn is_probable_prime(n: &BigUint) -> bool {
    let two = BigUint::from(2u8);
    if n <= &BigUint::from(3u8) {
        return false;
    }
    if n % &two == BigUint::from(0u8) {
        return false;
    }
    for p in [3u64, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == &BigUint::from(p) {
            return true;
        }
        if n % p == BigUint::from(0u8) {
            return false;
        }
    }
    let one = BigUint::from(1u8);
    let n_minus_one = n - &one;
    let mut d = n_minus_one.clone();
    let mut s = 0;
    while &d % &two == BigUint::from(0u8) {
        d >>= 1;
        s += 1;
    }
    // Deterministic for u64; a strong probable-prime screen above 64 bits.
    for base in [
        2u64, 325, 9375, 28178, 450775, 9780504, 1795265022, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31,
        37, 41, 43, 47, 53, 59, 61,
    ] {
        let a = BigUint::from(base) % n;
        if a == BigUint::from(0u8) {
            continue;
        }
        let mut x = a.modpow(&d, n);
        if x == one || x == n_minus_one {
            continue;
        }
        let mut passed = false;
        for _ in 1..s {
            x = (&x * &x) % n;
            if x == n_minus_one {
                passed = true;
                break;
            }
        }
        if !passed {
            return false;
        }
    }
    true
}

/// Homogeneous Weierstrass coordinates: x = X/Z, y = Y/Z. Z=0 is infinity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WeierstrassProjective {
    pub x: FieldInt,
    pub y: FieldInt,
    pub z: FieldInt,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WeierstrassAffine {
    pub x: FieldInt,
    pub y: FieldInt,
}

/// Extended Edwards coordinates: x=X/Z, y=Y/Z, T=XY/Z, Z!=0.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EdwardsExtended {
    pub x: FieldInt,
    pub y: FieldInt,
    pub t: FieldInt,
    pub z: FieldInt,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EdwardsAffine {
    pub x: FieldInt,
    pub y: FieldInt,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WeierstrassCurve {
    pub field: PrimeField,
    pub a: FieldInt,
    pub b: FieldInt,
}

impl WeierstrassCurve {
    pub fn new(
        field: PrimeField,
        a: impl Into<FieldInt>,
        b: impl Into<FieldInt>,
    ) -> Result<Self, CoordinateError> {
        let a = a.into();
        let b = b.into();
        if !field.valid(&[a, b]) {
            return Err(CoordinateError::NonCanonicalCoordinate);
        }
        let a3 = field.mul(field.mul(a, a), a);
        let b2 = field.mul(b, b);
        if field.add(field.mul(4u64, a3), field.mul(27u64, b2)) == 0 {
            return Err(CoordinateError::SingularCurve);
        }
        Ok(Self { field, a, b })
    }

    pub fn validate_affine(self, q: WeierstrassAffine) -> Result<(), CoordinateError> {
        let f = self.field;
        if !f.valid(&[q.x, q.y]) {
            return Err(CoordinateError::NonCanonicalCoordinate);
        }
        let rhs = f.add(
            f.add(f.mul(f.mul(q.x, q.x), q.x), f.mul(self.a, q.x)),
            self.b,
        );
        if f.mul(q.y, q.y) != rhs {
            return Err(CoordinateError::InvalidPoint);
        }
        Ok(())
    }

    pub fn validate_projective(self, p: WeierstrassProjective) -> Result<(), CoordinateError> {
        let f = self.field;
        if !f.valid(&[p.x, p.y, p.z]) {
            return Err(CoordinateError::NonCanonicalCoordinate);
        }
        if p.z == 0 {
            return if p.x == 0 && p.y != 0 {
                Ok(())
            } else {
                Err(CoordinateError::InvalidPoint)
            };
        }
        let z2 = f.mul(p.z, p.z);
        let z3 = f.mul(z2, p.z);
        let lhs = f.mul(f.mul(p.y, p.y), p.z);
        let rhs = f.add(
            f.add(f.mul(f.mul(p.x, p.x), p.x), f.mul(self.a, f.mul(p.x, z2))),
            f.mul(self.b, z3),
        );
        if lhs != rhs {
            return Err(CoordinateError::InvalidPoint);
        }
        Ok(())
    }

    /// Renes–Costello–Batina mixed complete addition as transcribed in §2.2.
    /// The complete-formula guarantee applies to the paper's prime-order curve
    /// setting; callers must establish that property for their curve.
    pub fn mixed_add(
        self,
        p: WeierstrassProjective,
        q: WeierstrassAffine,
    ) -> Result<WeierstrassProjective, CoordinateError> {
        self.validate_projective(p)?;
        self.validate_affine(q)?;
        let f = self.field;
        let xz = f.add(p.x, f.mul(q.x, p.z));
        let xy = f.mul(p.x, q.x);
        let yy = f.mul(p.y, q.y);
        let cross = f.add(f.mul(p.x, q.y), f.mul(q.x, p.y));
        let yz = f.add(p.y, f.mul(q.y, p.z));
        let axz_3bz = f.add(f.mul(self.a, xz), f.mul(f.mul(3, self.b), p.z));
        let r_minus = f.sub(yy, axz_3bz);
        let r_plus = f.add(yy, axz_3bz);
        let s = f.add(f.mul(3, xy), f.mul(self.a, p.z));
        let t = f.sub(
            f.add(f.mul(self.a, xy), f.mul(f.mul(3, self.b), xz)),
            f.mul(f.mul(self.a, self.a), p.z),
        );
        let out = WeierstrassProjective {
            x: f.sub(f.mul(cross, r_minus), f.mul(yz, t)),
            y: f.add(f.mul(s, t), f.mul(r_minus, r_plus)),
            z: f.add(f.mul(yz, r_plus), f.mul(cross, s)),
        };
        self.validate_projective(out)?;
        Ok(out)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TwistedEdwardsCurve {
    pub field: PrimeField,
    pub a: FieldInt,
    pub d: FieldInt,
}

impl TwistedEdwardsCurve {
    pub fn new(
        field: PrimeField,
        a: impl Into<FieldInt>,
        d: impl Into<FieldInt>,
    ) -> Result<Self, CoordinateError> {
        let a = a.into();
        let d = d.into();
        if !field.valid(&[a, d]) {
            return Err(CoordinateError::NonCanonicalCoordinate);
        }
        if a == 0 || d == 0 || a == d {
            return Err(CoordinateError::SingularCurve);
        }
        Ok(Self { field, a, d })
    }

    pub fn validate_affine(self, q: EdwardsAffine) -> Result<(), CoordinateError> {
        let f = self.field;
        if !f.valid(&[q.x, q.y]) {
            return Err(CoordinateError::NonCanonicalCoordinate);
        }
        let x2 = f.mul(q.x, q.x);
        let y2 = f.mul(q.y, q.y);
        if f.add(f.mul(self.a, x2), y2) != f.add(1, f.mul(self.d, f.mul(x2, y2))) {
            return Err(CoordinateError::InvalidPoint);
        }
        Ok(())
    }

    pub fn validate_extended(self, p: EdwardsExtended) -> Result<(), CoordinateError> {
        let f = self.field;
        if !f.valid(&[p.x, p.y, p.t, p.z]) {
            return Err(CoordinateError::NonCanonicalCoordinate);
        }
        if p.z == 0 || f.mul(p.t, p.z) != f.mul(p.x, p.y) {
            return Err(CoordinateError::InvalidPoint);
        }
        let x2 = f.mul(p.x, p.x);
        let y2 = f.mul(p.y, p.y);
        let z2 = f.mul(p.z, p.z);
        if f.add(f.mul(self.a, x2), y2) != f.add(z2, f.mul(self.d, f.mul(p.t, p.t))) {
            return Err(CoordinateError::InvalidPoint);
        }
        Ok(())
    }

    /// Unified mixed addition from §2.2. The denominators 1±d*x1*x2*y1*y2
    /// must not vanish for the selected inputs; invalid outputs are rejected.
    pub fn mixed_add(
        self,
        p: EdwardsExtended,
        q: EdwardsAffine,
    ) -> Result<EdwardsExtended, CoordinateError> {
        self.validate_extended(p)?;
        self.validate_affine(q)?;
        let f = self.field;
        let xy = f.add(f.mul(p.x, q.y), f.mul(p.y, q.x));
        let yy_axx = f.sub(f.mul(p.y, q.y), f.mul(self.a, f.mul(p.x, q.x)));
        let dt = f.mul(self.d, f.mul(p.t, f.mul(q.x, q.y)));
        let minus = f.sub(p.z, dt);
        let plus = f.add(p.z, dt);
        let out = EdwardsExtended {
            x: f.mul(xy, minus),
            y: f.mul(yy_axx, plus),
            t: f.mul(xy, yy_axx),
            z: f.mul(minus, plus),
        };
        self.validate_extended(out)?;
        Ok(out)
    }
}

/// Algebraic operation counts for an in-place reversible addition, from
/// Huang et al. Table 1. These are not bit-gate counts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ReversibleAdditionOps {
    pub inversions: u16,
    pub divisions: u16,
    pub multiplications: u16,
    pub squarings: u16,
    pub additions: u16,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PrimeShorForm {
    AffineWeierstrass,
    ProjectiveWeierstrass,
    ExtendedEdwards,
}

/// Paper Tables 2–3, evaluated at field width `n`. These estimates are for
/// one reversible point addition, not a whole ECDLP circuit. Projective rows
/// omit the cost of obtaining a history-independent point encoding and table
/// lookup. The paper labels the Table 2 gate column as gates (its prose calls
/// them T gates); this type preserves the table label without conversion.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ReportedAdditionResources {
    pub depth: f64,
    pub gates: f64,
    pub qubits: f64,
    pub encoding_cost_included: bool,
}

impl PrimeShorForm {
    pub const fn reversible_addition_ops(self) -> ReversibleAdditionOps {
        match self {
            Self::AffineWeierstrass => ReversibleAdditionOps {
                inversions: 0,
                divisions: 2,
                multiplications: 2,
                squarings: 1,
                additions: 9,
            },
            Self::ProjectiveWeierstrass => ReversibleAdditionOps {
                inversions: 0,
                divisions: 0,
                multiplications: 62,
                squarings: 0,
                additions: 72,
            },
            Self::ExtendedEdwards => ReversibleAdditionOps {
                inversions: 0,
                divisions: 0,
                multiplications: 32,
                squarings: 0,
                additions: 28,
            },
        }
    }

    /// A projective basis encoding needs a proven canonical or otherwise
    /// history-independent representation before a Shor circuit can use it.
    pub const fn needs_unique_encoding(self) -> bool {
        !matches!(self, Self::AffineWeierstrass)
    }

    pub fn reported_addition_resources(self, n: usize) -> ReportedAdditionResources {
        let n = n as f64;
        let (depth, gates, qubits) = match self {
            Self::AffineWeierstrass => (
                432.0 * n * n + 1.07 * 2f64.powi(14),
                1182.0 * n * n + 1.41 * 2f64.powi(16),
                11.0 * n + 18.9,
            ),
            Self::ProjectiveWeierstrass => (
                1326.8 * n * n + 1008.0 * n + 1.32 * 2f64.powi(16),
                2343.6 * n * n + 2160.0 * n + 1.36 * 2f64.powi(18),
                19.0 * n + 12.2,
            ),
            Self::ExtendedEdwards => (
                684.8 * n * n + 392.0 * n + 1.35 * 2f64.powi(15),
                1209.6 * n * n + 840.0 * n + 1.4 * 2f64.powi(17),
                18.0 * n + 12.2,
            ),
        };
        ReportedAdditionResources {
            depth,
            gates,
            qubits,
            encoding_cost_included: !self.needs_unique_encoding(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn h(text: &str) -> FieldInt {
        FieldInt::from_hex(text).unwrap()
    }
    fn fi(value: &BigUint) -> FieldInt {
        FieldInt::from_biguint(value).unwrap()
    }
    fn inv(x: &BigUint, p: &BigUint) -> BigUint {
        x.modpow(&(p - 2u8), p)
    }
    fn affine_w(point: WeierstrassProjective, p: &BigUint) -> Option<(BigUint, BigUint)> {
        if point.z == 0 {
            return None;
        }
        let zinv = inv(&point.z.to_biguint(), p);
        Some((
            (point.x.to_biguint() * &zinv) % p,
            (point.y.to_biguint() * zinv) % p,
        ))
    }

    fn check_wide_weierstrass(
        p_hex: &str,
        a_hex: &str,
        b_hex: &str,
        gx_hex: &str,
        gy_hex: &str,
        bits: u64,
    ) {
        let p = h(p_hex);
        let a = h(a_hex);
        let b = h(b_hex);
        assert_eq!(p.to_biguint().bits(), bits);
        let curve = WeierstrassCurve::new(PrimeField::new(p).unwrap(), a, b).unwrap();
        let q = WeierstrassAffine {
            x: h(gx_hex),
            y: h(gy_hex),
        };
        curve.validate_affine(q).unwrap();
        let modulus = p.to_biguint();
        let x = q.x.to_biguint();
        let y = q.y.to_biguint();
        let slope = ((BigUint::from(3u8) * &x * &x + a.to_biguint())
            * inv(&(BigUint::from(2u8) * &y % &modulus), &modulus))
            % &modulus;
        let expected_x = ((&slope * &slope + &modulus - (&x * 2u8 % &modulus)) % &modulus).clone();
        let expected_y = ((&slope * ((&x + &modulus - &expected_x) % &modulus) + &modulus - &y)
            % &modulus)
            .clone();
        for scale in [1u64, 7, 19] {
            let s = BigUint::from(scale);
            let point = WeierstrassProjective {
                x: fi(&(&x * &s % &modulus)),
                y: fi(&(&y * &s % &modulus)),
                z: fi(&s),
            };
            let sum = curve.mixed_add(point, q).unwrap();
            assert_eq!(
                affine_w(sum, &modulus),
                Some((expected_x.clone(), expected_y.clone()))
            );
        }
        let infinity = WeierstrassProjective {
            x: 0u64.into(),
            y: 1u64.into(),
            z: 0u64.into(),
        };
        assert_eq!(
            affine_w(curve.mixed_add(infinity, q).unwrap(), &modulus),
            Some((x.clone(), y.clone()))
        );
        let neg = WeierstrassProjective {
            x: q.x,
            y: fi(&(&modulus - &y)),
            z: 1u64.into(),
        };
        assert_eq!(affine_w(curve.mixed_add(neg, q).unwrap(), &modulus), None);
        assert_eq!(
            curve.validate_affine(WeierstrassAffine { x: p, y: q.y }),
            Err(CoordinateError::NonCanonicalCoordinate)
        );
    }

    #[test]
    fn published_weierstrass_curves_at_256_512_521_bits() {
        // P-256, brainpoolP512r1, P-521 constants already used by the suite's
        // `ecc::curve` and `ecc::curve_zoo` constructors.
        check_wide_weierstrass(
            "FFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFF",
            "FFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFC",
            "5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B",
            "6B17D1F2E12C4247F8BCE6E563A440F277037D812DEB33A0F4A13945D898C296",
            "4FE342E2FE1A7F9B8EE7EB4A7C0F9E162BCE33576B315ECECBB6406837BF51F5",
            256,
        );
        check_wide_weierstrass(
            "AADD9DB8DBE9C48B3FD4E6AE33C9FC07CB308DB3B3C9D20ED6639CCA703308717D4D9B009BC66842AECDA12AE6A380E62881FF2F2D82C68528AA6056583A48F3",
            "7830A3318B603B89E2327145AC234CC594CBDD8D3DF91610A83441CAEA9863BC2DED5D5AA8253AA10A2EF1C98B9AC8B57F1117A72BF2C7B9E7C1AC4D77FC94CA",
            "3DF91610A83441CAEA9863BC2DED5D5AA8253AA10A2EF1C98B9AC8B57F1117A72BF2C7B9E7C1AC4D77FC94CADC083E67984050B75EBAE5DD2809BD638016F723",
            "81AEE4BDD82ED9645A21322E9C4C6A9385ED9F70B5D916C1B43B62EEF4D0098EFF3B1F78E2D0D48D50D1687B93B97D5F7C6D5047406A5E688B352209BCB9F822",
            "7DDE385D566332ECC0EABFA9CF7822FDF209F70024A57B1AA000C55B881F8111B2DCDE494A5F485E5BCA4BD88A2763AED1CA2B2FA8F0540678CD1E0F3AD80892", 512);
        check_wide_weierstrass(
            "1FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
            "1FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFC",
            "51953EB9618E1C9A1F929A21A0B68540EEA2DA725B99B315F3B8B489918EF109E156193951EC7E937B1652C0BD3BB1BF073573DF883D2C34F1EF451FD46B503F00",
            "C6858E06B70404E9CD9E3ECB662395B4429C648139053FB521F828AF606B4D3DBAA14B5E77EFE75928FE1DC127A2FFA8DE3348B3C1856A429BF97E7E31C2E5BD66",
            "11839296A789A3BC0045C8A5FB42C7D1BD998F54449579B446817AFBD17273E662C97EE72995EF42640C550B9013FAD0761353C7086A272C24088BE94769FD16650", 521);
    }

    #[test]
    fn edwards25519_wide_mixed_add() {
        let p = (BigUint::from(1u8) << 255) - 19u8;
        let field = PrimeField::new(fi(&p)).unwrap();
        let a = fi(&(&p - 1u8));
        let d = fi(&((&p - 121665u32) * inv(&BigUint::from(121666u32), &p) % &p));
        let curve = TwistedEdwardsCurve::new(field, a, d).unwrap();
        let x = BigUint::parse_bytes(
            b"15112221349535400772501151409588531511454012693041857206046113283949847762202",
            10,
        )
        .unwrap();
        let y = BigUint::from(4u8) * inv(&BigUint::from(5u8), &p) % &p;
        let q = EdwardsAffine {
            x: fi(&x),
            y: fi(&y),
        };
        curve.validate_affine(q).unwrap();
        let dxxyy = d.to_biguint() * &x * &x * &y * &y % &p;
        let expected_x =
            (BigUint::from(2u8) * &x * &y * inv(&((BigUint::from(1u8) + &dxxyy) % &p), &p)) % &p;
        let expected_y = ((&y * &y + &x * &x) * inv(&((&p + 1u8 - &dxxyy) % &p), &p)) % &p;
        for scale in [1u64, 7, 19] {
            let s = BigUint::from(scale);
            let point = EdwardsExtended {
                x: fi(&(&x * &s % &p)),
                y: fi(&(&y * &s % &p)),
                t: fi(&(&x * &y * &s % &p)),
                z: fi(&s),
            };
            let sum = curve.mixed_add(point, q).unwrap();
            let iz = inv(&sum.z.to_biguint(), &p);
            assert_eq!((sum.x.to_biguint() * &iz) % &p, expected_x);
            assert_eq!((sum.y.to_biguint() * iz) % &p, expected_y);
        }
    }

    #[test]
    fn width_and_modulus_guards() {
        assert_eq!(FieldInt::from([u64::MAX; 4]).to_biguint().bits(), 256);
        assert_eq!(FieldInt::from([u64::MAX; 8]).to_biguint().bits(), 512);
        let wide = BigUint::from(1u8) << 522;
        assert_eq!(
            FieldInt::from_biguint(&wide),
            Err(CoordinateError::CoordinateTooWide)
        );
        assert_eq!(PrimeField::new(91u64), Err(CoordinateError::InvalidField));
        assert_eq!(PrimeField::new(3u64), Err(CoordinateError::InvalidField));
        let p521 = (BigUint::from(1u8) << 521) - 1u8;
        assert_eq!(PrimeField::new(fi(&p521)).unwrap().0.to_biguint(), p521);
    }
}
