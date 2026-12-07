//! Prime-field coordinate forms used by mixed point addition in Shor resource
//! estimates. See Huang et al., arXiv:2502.12441v1, §§2–4.
//!
//! The arithmetic uses `u64` residues for bounded reference checks; the
//! symbolic resource formulas accept an arbitrary prime-field bit width.
//! These are classical field formulas and operation-count records, not a
//! reversible circuit. Projective representatives are not unique: a quantum
//! point register needs a history-independent encoding before these formulas
//! can be used in Shor's interference step. The paper assumes such an encoding
//! for its projective resource estimates and does not supply one for prime
//! fields.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CoordinateError {
    InvalidField,
    SingularCurve,
    InvalidPoint,
    NonCanonicalCoordinate,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PrimeField(pub u64);

impl PrimeField {
    pub fn new(p: u64) -> Result<Self, CoordinateError> {
        if p <= 3 || p % 2 == 0 || !is_prime_u64(p) {
            return Err(CoordinateError::InvalidField);
        }
        Ok(Self(p))
    }

    fn add(self, a: u64, b: u64) -> u64 {
        ((a as u128 + b as u128) % self.0 as u128) as u64
    }

    fn sub(self, a: u64, b: u64) -> u64 {
        ((a as u128 + self.0 as u128 - b as u128) % self.0 as u128) as u64
    }

    fn mul(self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.0 as u128) as u64
    }

    fn valid(self, values: &[u64]) -> bool {
        values.iter().all(|&v| v < self.0)
    }
}

// Deterministic Miller–Rabin bases for the full u64 range.
fn is_prime_u64(n: u64) -> bool {
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    if n < 2 {
        return false;
    }
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n % p == 0 {
            return false;
        }
    }
    let s = (n - 1).trailing_zeros();
    let d = (n - 1) >> s;
    let mul = |a: u64, b: u64| ((a as u128 * b as u128) % n as u128) as u64;
    for base in BASES {
        let a = base % n;
        if a == 0 {
            continue;
        }
        let mut x = 1;
        let mut power = a;
        let mut exponent = d;
        while exponent > 0 {
            if exponent & 1 == 1 {
                x = mul(x, power);
            }
            power = mul(power, power);
            exponent >>= 1;
        }
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mul(x, x);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

/// Homogeneous Weierstrass coordinates: x = X/Z, y = Y/Z. Z=0 is infinity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WeierstrassProjective {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WeierstrassAffine {
    pub x: u64,
    pub y: u64,
}

/// Extended Edwards coordinates: x=X/Z, y=Y/Z, T=XY/Z, Z!=0.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EdwardsExtended {
    pub x: u64,
    pub y: u64,
    pub t: u64,
    pub z: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EdwardsAffine {
    pub x: u64,
    pub y: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WeierstrassCurve {
    pub field: PrimeField,
    pub a: u64,
    pub b: u64,
}

impl WeierstrassCurve {
    pub fn new(field: PrimeField, a: u64, b: u64) -> Result<Self, CoordinateError> {
        if !field.valid(&[a, b]) {
            return Err(CoordinateError::NonCanonicalCoordinate);
        }
        let a3 = field.mul(field.mul(a, a), a);
        let b2 = field.mul(b, b);
        if field.add(field.mul(4 % field.0, a3), field.mul(27 % field.0, b2)) == 0 {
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
    pub a: u64,
    pub d: u64,
}

impl TwistedEdwardsCurve {
    pub fn new(field: PrimeField, a: u64, d: u64) -> Result<Self, CoordinateError> {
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

    fn inverse(x: u64, p: u64) -> u64 {
        (1..p).find(|&i| (x * i) % p == 1).unwrap()
    }

    fn w_affine(p: WeierstrassProjective, modulus: u64) -> Option<(u64, u64)> {
        if p.z == 0 {
            return None;
        }
        let iz = inverse(p.z, modulus);
        Some((p.x * iz % modulus, p.y * iz % modulus))
    }

    fn e_affine(p: EdwardsExtended, modulus: u64) -> (u64, u64) {
        let iz = inverse(p.z, modulus);
        (p.x * iz % modulus, p.y * iz % modulus)
    }

    #[test]
    fn weierstrass_mixed_add_matches_group_law() {
        let f = PrimeField::new(97).unwrap();
        // y^2 = x^3 + 10 has prime order 103 over F_97; enumerate every affine input, including
        // doubling, opposites and arbitrary nonzero projective scales.
        let curve = WeierstrassCurve::new(f, 0, 10).unwrap();
        let points: Vec<_> = (0..97)
            .flat_map(|x| {
                (0..97).filter_map(move |y| {
                    let q = WeierstrassAffine { x, y };
                    curve.validate_affine(q).is_ok().then_some(q)
                })
            })
            .collect();
        for &a in &points {
            for &b in &points {
                let expected = if a.x == b.x && (a.y + b.y) % 97 == 0 {
                    None
                } else {
                    let slope = if a == b {
                        ((3 * a.x * a.x) * inverse(2 * a.y % 97, 97)) % 97
                    } else {
                        ((b.y + 97 - a.y) * inverse((b.x + 97 - a.x) % 97, 97)) % 97
                    };
                    let x = (slope * slope + 194 - a.x - b.x) % 97;
                    let y = (slope * ((a.x + 97 - x) % 97) + 97 - a.y) % 97;
                    Some((x, y))
                };
                for scale in [1, 7] {
                    let p = WeierstrassProjective {
                        x: a.x * scale % 97,
                        y: a.y * scale % 97,
                        z: scale,
                    };
                    let sum = curve.mixed_add(p, b).unwrap();
                    assert_eq!(w_affine(sum, 97), expected, "{a:?} + {b:?}, scale {scale}");
                }
            }
        }
        for &q in &points {
            let infinity = WeierstrassProjective { x: 0, y: 1, z: 0 };
            assert_eq!(
                w_affine(curve.mixed_add(infinity, q).unwrap(), 97),
                Some((q.x, q.y))
            );
        }
    }

    #[test]
    fn edwards_mixed_add_matches_affine_formula() {
        let f = PrimeField::new(97).unwrap();
        let curve = TwistedEdwardsCurve::new(f, 96, 5).unwrap();
        let points: Vec<_> = (0..97)
            .flat_map(|x| {
                (0..97).filter_map(move |y| {
                    let q = EdwardsAffine { x, y };
                    curve.validate_affine(q).is_ok().then_some(q)
                })
            })
            .collect();
        for &a in &points {
            for &b in &points {
                let dxxyy = 5 * (a.x * a.y % 97) * (b.x * b.y % 97) % 97;
                let den_x = (1 + dxxyy) % 97;
                let den_y = (98 - dxxyy) % 97;
                if den_x == 0 || den_y == 0 {
                    continue;
                }
                let x = ((a.x * b.y + a.y * b.x) % 97) * inverse(den_x, 97) % 97;
                let y = ((a.y * b.y + a.x * b.x) % 97) * inverse(den_y, 97) % 97;
                for scale in [1, 7] {
                    let p = EdwardsExtended {
                        x: a.x * scale % 97,
                        y: a.y * scale % 97,
                        t: a.x * a.y % 97 * scale % 97,
                        z: scale,
                    };
                    let sum = curve.mixed_add(p, b).unwrap();
                    assert_eq!(e_affine(sum, 97), (x, y), "{a:?} + {b:?}, scale {scale}");
                }
            }
        }
    }

    #[test]
    fn cost_types_preserve_paper_tables_and_encoding_boundary() {
        assert_eq!(
            PrimeShorForm::AffineWeierstrass
                .reversible_addition_ops()
                .divisions,
            2
        );
        assert_eq!(
            PrimeShorForm::ProjectiveWeierstrass
                .reversible_addition_ops()
                .multiplications,
            62
        );
        assert_eq!(
            PrimeShorForm::ExtendedEdwards
                .reversible_addition_ops()
                .multiplications,
            32
        );
        assert!(!PrimeShorForm::AffineWeierstrass.needs_unique_encoding());
        assert!(PrimeShorForm::ExtendedEdwards.needs_unique_encoding());
        assert_eq!(
            PrimeShorForm::ProjectiveWeierstrass
                .reported_addition_resources(256)
                .qubits,
            4876.2
        );
        assert!(
            !PrimeShorForm::ExtendedEdwards
                .reported_addition_resources(256)
                .encoding_cost_included
        );
        assert_eq!(PrimeField::new(91), Err(CoordinateError::InvalidField));
    }
}
