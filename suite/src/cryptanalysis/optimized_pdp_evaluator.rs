//! Counted, standard-library-only prime-field PDP evaluators.
//!
//! The tables in this module expose two useful decompositions of Semaev's
//! fourth summation polynomial.  If `A_i(T) = S_3(x_R, x_i, T)` and
//! `B_jk(T) = S_3(x_j, x_k, T)`, then
//!
//! ```text
//! S_4(x_R, x_i, x_j, x_k) = Res_T(A_i(T), B_jk(T)).
//! ```
//!
//! `A_i` is shared by every pair `(j,k)` for one target, while `B_jk` is
//! shared by every target and every `i`.  The formal quadratic resultant is
//! used only as a *screen*: every zero is followed by exact affine-root
//! classification and direct group-law verification.  In particular, the
//! formal resultant can vanish because both quadratics have their root at
//! infinity.  Such candidates are flagged, never mistaken for witnesses, and
//! never cause a nonzero-resultant candidate to be discarded.
//!
//! All arithmetic uses canonical `u64` residues and `u128` products.  The
//! caller supplies the prime modulus (there is deliberately no expensive
//! implicit primality test).  This module is analytical, not constant-time.

use std::collections::BTreeSet;

/// Primitive field-operation counts.  Inversion and square-root internals are
/// charged once in their own columns rather than being hidden as multiplies.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Ops {
    pub adds: u64,
    pub muls: u64,
    pub invs: u64,
    pub sqrts: u64,
}

impl Ops {
    /// Accumulate another operation count.
    pub fn merge(&mut self, other: Self) {
        self.adds += other.adds;
        self.muls += other.muls;
        self.invs += other.invs;
        self.sqrts += other.sqrts;
    }

    /// Total primitive calls, without assigning implementation-dependent
    /// inversion or square-root weights.
    pub fn total(self) -> u64 {
        self.adds + self.muls + self.invs + self.sqrts
    }
}

/// A prime field with canonical representatives in `0..p`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp {
    pub p: u64,
}

impl Fp {
    /// Construct a field.  `p` must be an odd prime; validating that promise
    /// is left to the caller so constructing a large field remains cheap.
    pub fn new(p: u64) -> Result<Self, String> {
        if p < 3 || p % 2 == 0 {
            return Err("the modulus must be an odd prime".to_string());
        }
        Ok(Self { p })
    }

    #[inline]
    pub fn add(self, a: u64, b: u64, ops: &mut Ops) -> u64 {
        ops.adds += 1;
        ((a as u128 + b as u128) % self.p as u128) as u64
    }

    #[inline]
    pub fn sub(self, a: u64, b: u64, ops: &mut Ops) -> u64 {
        ops.adds += 1;
        ((a as u128 + self.p as u128 - b as u128) % self.p as u128) as u64
    }

    #[inline]
    pub fn neg(self, a: u64, ops: &mut Ops) -> u64 {
        ops.adds += 1;
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn mul(self, a: u64, b: u64, ops: &mut Ops) -> u64 {
        ops.muls += 1;
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    /// Fermat inversion.  The exponentiation's products are included in the
    /// single inversion charge, not additionally in `muls`.
    pub fn inv(self, a: u64, ops: &mut Ops) -> Option<u64> {
        if a == 0 {
            return None;
        }
        ops.invs += 1;
        Some(raw_pow(a, self.p - 2, self.p))
    }

    /// Tonelli-Shanks square root.  Either root may be returned.
    pub fn sqrt(self, a: u64, ops: &mut Ops) -> Option<u64> {
        ops.sqrts += 1;
        raw_sqrt(a, self.p)
    }
}

fn raw_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

fn raw_pow(mut base: u64, mut exponent: u64, p: u64) -> u64 {
    let mut result = 1;
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = raw_mul(result, base, p);
        }
        base = raw_mul(base, base, p);
        exponent >>= 1;
    }
    result
}

fn raw_sqrt(a: u64, p: u64) -> Option<u64> {
    if a == 0 {
        return Some(0);
    }
    if raw_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(raw_pow(a, (p + 1) / 4, p));
    }

    let mut odd = p - 1;
    let mut twos = 0u32;
    while odd % 2 == 0 {
        odd /= 2;
        twos += 1;
    }
    let mut nonresidue = 2;
    while raw_pow(nonresidue, (p - 1) / 2, p) != p - 1 {
        nonresidue += 1;
    }
    let mut m = twos;
    let mut c = raw_pow(nonresidue, odd, p);
    let mut t = raw_pow(a, odd, p);
    let mut root = raw_pow(a, (odd + 1) / 2, p);
    while t != 1 {
        let mut i = 1;
        let mut t2i = raw_mul(t, t, p);
        while t2i != 1 {
            t2i = raw_mul(t2i, t2i, p);
            i += 1;
        }
        let b = raw_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = raw_mul(b, b, p);
        t = raw_mul(t, c, p);
        root = raw_mul(root, b, p);
    }
    Some(root)
}

/// An affine or infinite point on a short Weierstrass curve.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

/// `E: y^2 = x^3 + a*x + b` over `F_p`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub fp: Fp,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    /// Construct a nonsingular short Weierstrass curve.
    pub fn new(p: u64, a: u64, b: u64) -> Result<Self, String> {
        let fp = Fp::new(p)?;
        let a = a % p;
        let b = b % p;
        let mut ops = Ops::default();
        let a2 = fp.mul(a, a, &mut ops);
        let a3 = fp.mul(a2, a, &mut ops);
        let b2 = fp.mul(b, b, &mut ops);
        let four_a3 = fp.add(fp.add(a3, a3, &mut ops), fp.add(a3, a3, &mut ops), &mut ops);
        let nine_b2 = fp.mul(b2, 9 % p, &mut ops);
        let discriminant = fp.add(
            four_a3,
            fp.add(nine_b2, fp.add(nine_b2, nine_b2, &mut ops), &mut ops),
            &mut ops,
        );
        if discriminant == 0 {
            return Err("singular short Weierstrass curve".to_string());
        }
        Ok(Self { fp, a, b })
    }

    /// Check the curve equation, including the point at infinity.
    pub fn contains(self, point: Point) -> bool {
        match point {
            Point::Infinity => true,
            Point::Affine { x, y } if x < self.fp.p && y < self.fp.p => {
                let mut ops = Ops::default();
                let y2 = self.fp.mul(y, y, &mut ops);
                let x2 = self.fp.mul(x, x, &mut ops);
                let x3 = self.fp.mul(x2, x, &mut ops);
                let ax = self.fp.mul(self.a, x, &mut ops);
                y2 == self.fp.add(self.fp.add(x3, ax, &mut ops), self.b, &mut ops)
            }
            Point::Affine { .. } => false,
        }
    }

    /// Counted affine group addition, with explicit inverse and doubling
    /// cases.  Inputs must be canonical points on this curve.
    pub fn add(self, left: Point, right: Point, ops: &mut Ops) -> Point {
        let f = self.fp;
        match (left, right) {
            (Point::Infinity, point) | (point, Point::Infinity) => point,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 && f.add(y1, y2, ops) == 0 {
                    return Point::Infinity;
                }
                let slope = if x1 == x2 {
                    let x1_squared = f.mul(x1, x1, ops);
                    let three_x1_squared =
                        f.add(f.add(x1_squared, x1_squared, ops), x1_squared, ops);
                    let numerator = f.add(three_x1_squared, self.a, ops);
                    let denominator = f.add(y1, y1, ops);
                    let inverse = f.inv(denominator, ops).expect("nonzero doubling slope");
                    f.mul(numerator, inverse, ops)
                } else {
                    let numerator = f.sub(y2, y1, ops);
                    let denominator = f.sub(x2, x1, ops);
                    let inverse = f.inv(denominator, ops).expect("distinct abscissae");
                    f.mul(numerator, inverse, ops)
                };
                let slope_squared = f.mul(slope, slope, ops);
                let x3 = f.sub(f.sub(slope_squared, x1, ops), x2, ops);
                let y3 = f.sub(f.mul(slope, f.sub(x1, x3, ops), ops), y1, ops);
                Point::Affine { x: x3, y: y3 }
            }
        }
    }

    fn signed(self, point: Point, sign: i8, ops: &mut Ops) -> Point {
        match (point, sign) {
            (Point::Affine { x, y }, -1) => Point::Affine {
                x,
                y: self.fp.neg(y, ops),
            },
            _ => point,
        }
    }
}

/// A factor base with exactly one canonical lift per distinct abscissa.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FactorBase {
    pub points: Vec<Point>,
}

impl FactorBase {
    pub fn new(curve: Curve, points: Vec<Point>) -> Result<Self, String> {
        let mut xs = BTreeSet::new();
        for &point in &points {
            let Point::Affine { x, .. } = point else {
                return Err("factor-base points must be affine".to_string());
            };
            if !curve.contains(point) {
                return Err("factor-base point is not on the curve".to_string());
            }
            if !xs.insert(x) {
                return Err("factor-base abscissae must be distinct".to_string());
            }
        }
        if points.is_empty() {
            return Err("factor base must not be empty".to_string());
        }
        Ok(Self { points })
    }

    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    pub fn x(&self, index: usize) -> u64 {
        match self.points[index] {
            Point::Affine { x, .. } => x,
            Point::Infinity => unreachable!("validated factor base is affine"),
        }
    }
}

/// Ascending coefficients `c0 + c1*T + c2*T^2` of an `S_3` quadratic.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct S3Coefficients {
    pub c0: u64,
    pub c1: u64,
    pub c2: u64,
}

impl S3Coefficients {
    pub fn degree(self) -> Option<usize> {
        if self.c2 != 0 {
            Some(2)
        } else if self.c1 != 0 {
            Some(1)
        } else if self.c0 != 0 {
            Some(0)
        } else {
            None
        }
    }

    pub fn evaluate(self, x: u64, fp: Fp, ops: &mut Ops) -> u64 {
        let linear = fp.add(fp.mul(self.c1, x, ops), self.c0, ops);
        fp.add(fp.mul(self.c2, fp.mul(x, x, ops), ops), linear, ops)
    }
}

/// `S_3(x1,x2,T)` with one multiplication for `x1*x2` and shared sums.
pub fn s3_coefficients(curve: Curve, x1: u64, x2: u64, ops: &mut Ops) -> S3Coefficients {
    let f = curve.fp;
    let product = f.mul(x1, x2, ops);
    let sum = f.add(x1, x2, ops);
    let difference = f.sub(x1, x2, ops);
    let c2 = f.mul(difference, difference, ops);
    let product_plus_a = f.add(product, curve.a, ops);
    let mut middle = f.mul(sum, product_plus_a, ops);
    let two_b = f.add(curve.b, curve.b, ops);
    middle = f.add(middle, two_b, ops);
    let c1 = f.neg(f.add(middle, middle, ops), ops);
    let product_minus_a = f.sub(product, curve.a, ops);
    let square = f.mul(product_minus_a, product_minus_a, ops);
    let four_b = f.add(two_b, two_b, ops);
    let c0 = f.sub(square, f.mul(four_b, sum, ops), ops);
    S3Coefficients { c0, c1, c2 }
}

/// The three quadratic polynomials `beta_i(X)` in
/// `S_3(x3,X,T) = beta_2(X)*T^2 + beta_1(X)*T + beta_0(X)`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct S3PolynomialCoefficients {
    pub beta0: [u64; 3],
    pub beta1: [u64; 3],
    pub beta2: [u64; 3],
}

/// Precompute the target-independent `X = x3` coefficients used by `S_4`.
pub fn s3_polynomial_coefficients(
    curve: Curve,
    x3: u64,
    ops: &mut Ops,
) -> S3PolynomialCoefficients {
    let f = curve.fp;
    let x3_squared = f.mul(x3, x3, ops);
    let two_x3 = f.add(x3, x3, ops);
    let two_b = f.add(curve.b, curve.b, ops);
    let four_b = f.add(two_b, two_b, ops);
    let ax3 = f.mul(curve.a, x3, ops);
    // The explicit two-fold multiplications below are counted as additions.
    let ax3_plus_two_b = f.add(ax3, two_b, ops);
    let beta1_constant = f.neg(f.add(ax3_plus_two_b, ax3_plus_two_b, ops), ops);
    let beta1_linear = f.neg(f.add(x3_squared, curve.a, ops), ops);
    let beta1_linear = f.add(beta1_linear, beta1_linear, ops);
    let beta0_constant = f.sub(f.mul(curve.a, curve.a, ops), f.mul(four_b, x3, ops), ops);
    let beta0_linear = f.neg(f.add(f.add(ax3, ax3, ops), four_b, ops), ops);
    S3PolynomialCoefficients {
        beta0: [beta0_constant, beta0_linear, x3_squared],
        beta1: [beta1_constant, beta1_linear, f.neg(two_x3, ops)],
        beta2: [x3_squared, f.neg(two_x3, ops), 1],
    }
}

/// Target-dependent `A_i` table, reusable for every factor pair.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TargetTable {
    pub target: Point,
    pub quadratics: Vec<S3Coefficients>,
    pub setup_ops: Ops,
}

impl TargetTable {
    pub fn new(curve: Curve, base: &FactorBase, target: Point) -> Result<Self, String> {
        if target == Point::Infinity || !curve.contains(target) {
            return Err("target must be an affine point on the curve".to_string());
        }
        let Point::Affine { x: target_x, .. } = target else {
            unreachable!()
        };
        let mut setup_ops = Ops::default();
        let quadratics = (0..base.len())
            .map(|i| s3_coefficients(curve, target_x, base.x(i), &mut setup_ops))
            .collect();
        Ok(Self {
            target,
            quadratics,
            setup_ops,
        })
    }
}

/// Full symmetric factor-pair table.  Entry `(j,k)` is at `j*n+k`; storing
/// both orders keeps inner loops branch-free and makes reuse across targets
/// explicit.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PairTable {
    pub quadratics: Vec<S3Coefficients>,
    pub width: usize,
    pub setup_ops: Ops,
}

impl PairTable {
    pub fn new(curve: Curve, base: &FactorBase) -> Self {
        let mut setup_ops = Ops::default();
        let mut quadratics = vec![S3Coefficients::default(); base.len() * base.len()];
        for j in 0..base.len() {
            for k in j..base.len() {
                let coefficients = s3_coefficients(curve, base.x(j), base.x(k), &mut setup_ops);
                quadratics[j * base.len() + k] = coefficients;
                quadratics[k * base.len() + j] = coefficients;
            }
        }
        Self {
            quadratics,
            width: base.len(),
            setup_ops,
        }
    }

    pub fn get(&self, j: usize, k: usize) -> S3Coefficients {
        self.quadratics[j * self.width + k]
    }
}

/// Shared target-independent polynomial table for quartic construction.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct S3PolynomialTable {
    pub entries: Vec<S3PolynomialCoefficients>,
    pub setup_ops: Ops,
}

impl S3PolynomialTable {
    pub fn new(curve: Curve, base: &FactorBase) -> Self {
        let mut setup_ops = Ops::default();
        let entries = (0..base.len())
            .map(|i| s3_polynomial_coefficients(curve, base.x(i), &mut setup_ops))
            .collect();
        Self { entries, setup_ops }
    }
}

/// Build `S_4` in ascending quartic coefficients from shared precomputations.
pub fn s4_coefficients_from_precomputed(
    fp: Fp,
    alpha: S3Coefficients,
    beta: S3PolynomialCoefficients,
    ops: &mut Ops,
) -> [u64; 5] {
    let mut a = [0; 3];
    let mut b = [0; 3];
    let mut c = [0; 3];
    for k in 0..3 {
        a[k] = fp.sub(
            fp.mul(alpha.c2, beta.beta0[k], ops),
            fp.mul(alpha.c0, beta.beta2[k], ops),
            ops,
        );
        b[k] = fp.sub(
            fp.mul(alpha.c2, beta.beta1[k], ops),
            fp.mul(alpha.c1, beta.beta2[k], ops),
            ops,
        );
        c[k] = fp.sub(
            fp.mul(alpha.c1, beta.beta0[k], ops),
            fp.mul(alpha.c0, beta.beta1[k], ops),
            ops,
        );
    }
    let mut result = [0; 5];
    for degree in 0..5 {
        for i in 0..3 {
            for j in 0..3 {
                if i + j == degree {
                    let aa = fp.mul(a[i], a[j], ops);
                    let bc = fp.mul(b[i], c[j], ops);
                    result[degree] = fp.add(result[degree], fp.sub(aa, bc, ops), ops);
                }
            }
        }
    }
    result
}

/// Direct `S_4(x1,x2,x3,X)` coefficient construction.
pub fn s4_coefficients(curve: Curve, x1: u64, x2: u64, x3: u64, ops: &mut Ops) -> [u64; 5] {
    let alpha = s3_coefficients(curve, x1, x2, ops);
    let beta = s3_polynomial_coefficients(curve, x3, ops);
    s4_coefficients_from_precomputed(curve.fp, alpha, beta, ops)
}

pub fn s4_evaluate(coefficients: &[u64; 5], x: u64, fp: Fp, ops: &mut Ops) -> u64 {
    let mut value = coefficients[4];
    for &coefficient in coefficients[..4].iter().rev() {
        value = fp.add(fp.mul(value, x, ops), coefficient, ops);
    }
    value
}

/// Synthetic division by `T-root` using quotient-Horner recurrence.  Returns
/// the ascending quotient coefficients and exact remainder.  This is the
/// direct two-summand baseline; it is not claimed to replace a split-graph
/// quadratic-quotient implementation for a large dedicated factor base.
pub fn quotient_horner(
    coefficients: S3Coefficients,
    root: u64,
    fp: Fp,
    ops: &mut Ops,
) -> ([u64; 2], u64) {
    let q1 = coefficients.c2;
    let q0 = fp.add(coefficients.c1, fp.mul(root, q1, ops), ops);
    let remainder = fp.add(coefficients.c0, fp.mul(root, q0, ops), ops);
    ([q0, q1], remainder)
}

/// Formal quadratic resultant.  Keeping the formal degree two is important:
/// a shared root at infinity gives zero precisely when both `c2` vanish.
pub fn quadratic_resultant(
    fp: Fp,
    left: S3Coefficients,
    right: S3Coefficients,
    ops: &mut Ops,
) -> u64 {
    let a = fp.sub(
        fp.mul(left.c2, right.c0, ops),
        fp.mul(left.c0, right.c2, ops),
        ops,
    );
    let b = fp.sub(
        fp.mul(left.c2, right.c1, ops),
        fp.mul(left.c1, right.c2, ops),
        ops,
    );
    let c = fp.sub(
        fp.mul(left.c1, right.c0, ops),
        fp.mul(left.c0, right.c1, ops),
        ops,
    );
    fp.sub(fp.mul(a, a, ops), fp.mul(b, c, ops), ops)
}

/// Degree-drop and projective diagnostics for a formal resultant zero.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct DegeneracyFlags {
    pub left_degree_drop: bool,
    pub right_degree_drop: bool,
    pub common_root_at_infinity: bool,
    pub left_identically_zero: bool,
    pub right_identically_zero: bool,
}

/// Exact affine information accompanying the formal projective screen.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ProjectiveCommonRoot {
    pub resultant: u64,
    pub affine_roots: Vec<u64>,
    /// Both polynomials are zero, so every field element is a common root.
    pub all_affine: bool,
    pub flags: DegeneracyFlags,
}

fn roots_at_most_quadratic(polynomial: S3Coefficients, fp: Fp, ops: &mut Ops) -> Vec<u64> {
    match polynomial.degree() {
        None | Some(0) => Vec::new(),
        Some(1) => {
            let inverse = fp
                .inv(polynomial.c1, ops)
                .expect("nonzero linear coefficient");
            vec![fp.mul(fp.neg(polynomial.c0, ops), inverse, ops)]
        }
        Some(2) => {
            let discriminant = fp.sub(
                fp.mul(polynomial.c1, polynomial.c1, ops),
                fp.mul(4 % fp.p, fp.mul(polynomial.c2, polynomial.c0, ops), ops),
                ops,
            );
            let Some(square_root) = fp.sqrt(discriminant, ops) else {
                return Vec::new();
            };
            let denominator = fp.add(polynomial.c2, polynomial.c2, ops);
            let inverse = fp
                .inv(denominator, ops)
                .expect("nonzero quadratic coefficient");
            let minus_b = fp.neg(polynomial.c1, ops);
            let mut roots = vec![fp.mul(fp.add(minus_b, square_root, ops), inverse, ops)];
            if square_root != 0 {
                roots.push(fp.mul(fp.sub(minus_b, square_root, ops), inverse, ops));
            }
            roots.sort_unstable();
            roots
        }
        Some(_) => unreachable!(),
    }
}

/// Evaluate the formal resultant and, only when it vanishes, enumerate every
/// affine common root (without expanding an identically-zero polynomial into
/// a field-sized list).
pub fn projective_common_root(
    fp: Fp,
    left: S3Coefficients,
    right: S3Coefficients,
    ops: &mut Ops,
) -> ProjectiveCommonRoot {
    let resultant = quadratic_resultant(fp, left, right, ops);
    let flags = DegeneracyFlags {
        left_degree_drop: left.c2 == 0,
        right_degree_drop: right.c2 == 0,
        common_root_at_infinity: left.c2 == 0 && right.c2 == 0,
        left_identically_zero: left.degree().is_none(),
        right_identically_zero: right.degree().is_none(),
    };
    let mut result = ProjectiveCommonRoot {
        resultant,
        flags,
        ..ProjectiveCommonRoot::default()
    };
    if resultant != 0 {
        return result;
    }
    result.all_affine = result.flags.left_identically_zero && result.flags.right_identically_zero;
    let candidates = if result.flags.left_identically_zero {
        roots_at_most_quadratic(right, fp, ops)
    } else {
        roots_at_most_quadratic(left, fp, ops)
    };
    result.affine_roots = candidates
        .into_iter()
        .filter(|&root| right.evaluate(root, fp, ops) == 0 && left.evaluate(root, fp, ops) == 0)
        .collect();
    result
}

/// A natural signed two-summand relation, sorted by factor-base index.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Relation2 {
    pub indices: [usize; 2],
    pub signs: [i8; 2],
}

/// A natural signed three-summand relation, sorted by factor-base index.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Relation3 {
    pub indices: [usize; 3],
    pub signs: [i8; 3],
}

fn verify_sum(
    curve: Curve,
    base: &FactorBase,
    target: Point,
    terms: &[(usize, i8)],
    ops: &mut Ops,
) -> bool {
    let mut sum = Point::Infinity;
    for &(index, sign) in terms {
        sum = curve.add(sum, curve.signed(base.points[index], sign, ops), ops);
    }
    sum == target
}

pub fn verify_relation2(
    curve: Curve,
    base: &FactorBase,
    target: Point,
    relation: &Relation2,
) -> bool {
    verify_sum(
        curve,
        base,
        target,
        &[
            (relation.indices[0], relation.signs[0]),
            (relation.indices[1], relation.signs[1]),
        ],
        &mut Ops::default(),
    )
}

pub fn verify_relation3(
    curve: Curve,
    base: &FactorBase,
    target: Point,
    relation: &Relation3,
) -> bool {
    verify_sum(
        curve,
        base,
        target,
        &[
            (relation.indices[0], relation.signs[0]),
            (relation.indices[1], relation.signs[1]),
            (relation.indices[2], relation.signs[2]),
        ],
        &mut Ops::default(),
    )
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Search2Report {
    pub relations: BTreeSet<Relation2>,
    pub pairs_examined: u64,
    pub quotient_zeros: u64,
    pub degree_drops: u64,
    pub ops: Ops,
}

/// Two-summand arbitrary-target search using the direct quotient-Horner
/// baseline.  Repeated indices and all sign combinations are retained.
pub fn solve_two_quotient_horner(
    curve: Curve,
    base: &FactorBase,
    targets: &TargetTable,
) -> Search2Report {
    let mut report = Search2Report::default();
    for i in 0..base.len() {
        let coefficients = targets.quadratics[i];
        if coefficients.c2 == 0 {
            report.degree_drops += 1;
        }
        for j in i..base.len() {
            report.pairs_examined += 1;
            let (_, remainder) =
                quotient_horner(coefficients, base.x(j), curve.fp, &mut report.ops);
            if remainder != 0 {
                continue;
            }
            report.quotient_zeros += 1;
            for signs in [[1, 1], [1, -1], [-1, 1], [-1, -1]] {
                let relation = Relation2 {
                    indices: [i, j],
                    signs,
                };
                if verify_sum(
                    curve,
                    base,
                    targets.target,
                    &[(i, signs[0]), (j, signs[1])],
                    &mut report.ops,
                ) {
                    report.relations.insert(relation);
                }
            }
        }
    }
    report
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Search3Report {
    pub relations: BTreeSet<Relation3>,
    pub triples_examined: u64,
    pub resultant_zeros: u64,
    pub degenerate_resultant_zeros: u64,
    pub projective_only_zeros: u64,
    pub ops: Ops,
}

/// Three-summand arbitrary-target search with shared target/pair tables.
/// Every formal resultant zero is checked by the group law.  Thus degenerate
/// and projective-zero branches do not reduce natural relation yield.
pub fn solve_three_projective(
    curve: Curve,
    base: &FactorBase,
    targets: &TargetTable,
    pairs: &PairTable,
) -> Search3Report {
    assert_eq!(base.len(), targets.quadratics.len());
    assert_eq!(base.len(), pairs.width);
    let mut report = Search3Report::default();
    for i in 0..base.len() {
        for j in 0..base.len() {
            for k in j..base.len() {
                report.triples_examined += 1;
                let evaluation = projective_common_root(
                    curve.fp,
                    targets.quadratics[i],
                    pairs.get(j, k),
                    &mut report.ops,
                );
                if evaluation.resultant != 0 {
                    continue;
                }
                report.resultant_zeros += 1;
                let flags = &evaluation.flags;
                if flags.left_degree_drop
                    || flags.right_degree_drop
                    || flags.left_identically_zero
                    || flags.right_identically_zero
                {
                    report.degenerate_resultant_zeros += 1;
                }
                if flags.common_root_at_infinity
                    && evaluation.affine_roots.is_empty()
                    && !evaluation.all_affine
                {
                    report.projective_only_zeros += 1;
                }
                for sign_bits in 0..8 {
                    let mut terms = [
                        (i, if sign_bits & 1 == 0 { 1 } else { -1 }),
                        (j, if sign_bits & 2 == 0 { 1 } else { -1 }),
                        (k, if sign_bits & 4 == 0 { 1 } else { -1 }),
                    ];
                    terms.sort_by_key(|term| term.0);
                    let relation = Relation3 {
                        indices: [terms[0].0, terms[1].0, terms[2].0],
                        signs: [terms[0].1, terms[1].1, terms[2].1],
                    };
                    if verify_sum(
                        curve,
                        base,
                        targets.target,
                        &[
                            (relation.indices[0], relation.signs[0]),
                            (relation.indices[1], relation.signs[1]),
                            (relation.indices[2], relation.signs[2]),
                        ],
                        &mut report.ops,
                    ) {
                        report.relations.insert(relation);
                    }
                }
            }
        }
    }
    report
}

#[cfg(test)]
mod tests {
    use super::*;

    fn curve() -> Curve {
        Curve::new(97, 2, 3).unwrap()
    }

    fn point(x: u64, y: u64) -> Point {
        Point::Affine { x, y }
    }

    fn base() -> FactorBase {
        FactorBase::new(
            curve(),
            vec![point(0, 10), point(1, 43), point(3, 6), point(4, 47)],
        )
        .unwrap()
    }

    #[test]
    fn s3_and_s4_known_answer_vectors() {
        let curve = curve();
        let mut ops = Ops::default();
        let s3 = s3_coefficients(curve, 1, 2, &mut ops);
        assert_eq!((s3.c2, s3.c1, s3.c0), (1, 61, 61));
        assert_eq!(s3.evaluate(3, curve.fp, &mut ops), 59);
        let s4 = s4_coefficients(curve, 1, 2, 3, &mut ops);
        assert_eq!(s4, [28, 1, 42, 10, 86]);
        assert_eq!(s4_evaluate(&s4, 4, curve.fp, &mut ops), 80);
        assert!(ops.muls > 0 && ops.adds > 0);
    }

    #[test]
    fn precomputed_s4_matches_direct_for_every_entry() {
        let curve = curve();
        let base = base();
        let target = point(4, 50);
        let targets = TargetTable::new(curve, &base, target).unwrap();
        let polynomials = S3PolynomialTable::new(curve, &base);
        let mut direct_ops = Ops::default();
        let mut cached_ops = Ops::default();
        for i in 0..base.len() {
            for j in 0..base.len() {
                let direct = s4_coefficients(curve, 4, base.x(i), base.x(j), &mut direct_ops);
                let cached = s4_coefficients_from_precomputed(
                    curve.fp,
                    targets.quadratics[i],
                    polynomials.entries[j],
                    &mut cached_ops,
                );
                assert_eq!(cached, direct);
            }
        }
        cached_ops.merge(targets.setup_ops);
        cached_ops.merge(polynomials.setup_ops);
        assert!(cached_ops.muls < direct_ops.muls);
        assert!(cached_ops.adds < direct_ops.adds);
    }

    #[test]
    fn quotient_horner_is_exact_including_degree_drops() {
        let fp = curve().fp;
        for coefficients in [
            S3Coefficients {
                c0: 1,
                c1: 61,
                c2: 1,
            },
            S3Coefficients {
                c0: 7,
                c1: 11,
                c2: 0,
            },
            S3Coefficients {
                c0: 9,
                c1: 0,
                c2: 0,
            },
            S3Coefficients::default(),
        ] {
            for root in 0..fp.p {
                let mut ops = Ops::default();
                let (quotient, remainder) = quotient_horner(coefficients, root, fp, &mut ops);
                assert_eq!(remainder, coefficients.evaluate(root, fp, &mut ops));
                for x in [0, 1, 2, 96] {
                    let quotient_value =
                        fp.add(quotient[0], fp.mul(quotient[1], x, &mut ops), &mut ops);
                    let reconstructed = fp.add(
                        fp.mul(fp.sub(x, root, &mut ops), quotient_value, &mut ops),
                        remainder,
                        &mut ops,
                    );
                    assert_eq!(reconstructed, coefficients.evaluate(x, fp, &mut ops));
                }
            }
        }
    }

    #[test]
    fn projective_zero_is_not_confused_with_an_affine_root() {
        let fp = curve().fp;
        let constant = S3Coefficients {
            c0: 1,
            c1: 0,
            c2: 0,
        };
        let linear = S3Coefficients {
            c0: 95,
            c1: 1,
            c2: 0,
        };
        let mut ops = Ops::default();
        let infinity_only = projective_common_root(fp, constant, constant, &mut ops);
        assert_eq!(infinity_only.resultant, 0);
        assert!(infinity_only.flags.common_root_at_infinity);
        assert!(infinity_only.affine_roots.is_empty());
        let one_affine = projective_common_root(fp, constant, linear, &mut ops);
        assert!(one_affine.affine_roots.is_empty());

        let left = S3Coefficients {
            c0: 2,
            c1: 94,
            c2: 1,
        };
        let right = S3Coefficients {
            c0: 6,
            c1: 92,
            c2: 1,
        };
        let common = projective_common_root(fp, left, right, &mut ops);
        assert_eq!(common.affine_roots, vec![2]);
        assert!(!common.flags.common_root_at_infinity);
    }

    #[test]
    fn identically_zero_branch_conserves_all_affine_roots() {
        let fp = curve().fp;
        let zero = S3Coefficients::default();
        let linear = S3Coefficients {
            c0: 95,
            c1: 1,
            c2: 0,
        };
        let mut ops = Ops::default();
        let one = projective_common_root(fp, zero, linear, &mut ops);
        assert_eq!(one.affine_roots, vec![2]);
        assert!(one.flags.left_identically_zero);
        let all = projective_common_root(fp, zero, zero, &mut ops);
        assert!(all.all_affine);
        assert!(all.affine_roots.is_empty());
    }

    #[test]
    fn arbitrary_target_two_summand_search_verifies_every_witness() {
        let curve = curve();
        let base = base();
        let target = point(4, 50);
        let targets = TargetTable::new(curve, &base, target).unwrap();
        let report = solve_two_quotient_horner(curve, &base, &targets);
        assert!(report
            .relations
            .iter()
            .all(|relation| verify_relation2(curve, &base, target, relation)));
        let mut brute = BTreeSet::new();
        for i in 0..base.len() {
            for j in i..base.len() {
                for signs in [[1, 1], [1, -1], [-1, 1], [-1, -1]] {
                    let relation = Relation2 {
                        indices: [i, j],
                        signs,
                    };
                    if verify_relation2(curve, &base, target, &relation) {
                        brute.insert(relation);
                    }
                }
            }
        }
        assert_eq!(report.relations, brute);
        assert_eq!(report.pairs_examined, 10);
    }

    #[test]
    fn three_summand_screen_has_no_yield_loss_on_degenerate_pairs() {
        let curve = curve();
        let base = base();
        let target = point(4, 50);
        let targets = TargetTable::new(curve, &base, target).unwrap();
        let pairs = PairTable::new(curve, &base);
        let report = solve_three_projective(curve, &base, &targets, &pairs);
        assert!(report.degenerate_resultant_zeros > 0);
        assert!(report
            .relations
            .iter()
            .all(|relation| verify_relation3(curve, &base, target, relation)));

        let mut brute = BTreeSet::new();
        let mut ops = Ops::default();
        for i in 0..base.len() {
            for j in i..base.len() {
                for k in j..base.len() {
                    for sign_bits in 0..8 {
                        let relation = Relation3 {
                            indices: [i, j, k],
                            signs: [
                                if sign_bits & 1 == 0 { 1 } else { -1 },
                                if sign_bits & 2 == 0 { 1 } else { -1 },
                                if sign_bits & 4 == 0 { 1 } else { -1 },
                            ],
                        };
                        if verify_relation3(curve, &base, target, &relation) {
                            brute.insert(relation);
                        }
                    }
                    let s4 = s4_coefficients(curve, 4, base.x(i), base.x(j), &mut ops);
                    let zero = s4_evaluate(&s4, base.x(k), curve.fp, &mut ops) == 0;
                    let any_sign = (0..8).any(|sign_bits| {
                        verify_relation3(
                            curve,
                            &base,
                            target,
                            &Relation3 {
                                indices: [i, j, k],
                                signs: [
                                    if sign_bits & 1 == 0 { 1 } else { -1 },
                                    if sign_bits & 2 == 0 { 1 } else { -1 },
                                    if sign_bits & 4 == 0 { 1 } else { -1 },
                                ],
                            },
                        )
                    });
                    assert_eq!(zero, any_sign, "S4/group disagreement at {i},{j},{k}");
                }
            }
        }
        assert_eq!(report.relations, brute);
        assert!(report.ops.total() > 0);
    }

    #[test]
    fn validation_rejects_off_curve_targets_and_duplicate_abscissae() {
        let curve = curve();
        let base = base();
        assert!(TargetTable::new(curve, &base, point(2, 2)).is_err());
        assert!(TargetTable::new(curve, &base, Point::Infinity).is_err());
        assert!(FactorBase::new(curve, vec![point(0, 10), point(0, 87)]).is_err());
        assert!(Curve::new(97, 0, 0).is_err());
    }

    #[test]
    fn montgomery_field_matches_exact_u128_and_batch_inv() {
        for &p in &[67u64, 97, 65521, 1_048_573, (1u64 << 61) - 1] {
            let mont = MontFp::new(p).unwrap();
            let fp = Fp::new(p).unwrap();
            let mut ops = Ops::default();
            let samples = [0u64, 1, 2, 3, p / 2, p - 2, p - 1, 12345 % p, 987654321 % p];
            for &a in &samples {
                let ma = mont.to_mont(a);
                assert_eq!(mont.from_mont(ma), a);
                for &b in &samples {
                    let mb = mont.to_mont(b);
                    assert_eq!(
                        mont.from_mont(mont.add(ma, mb, &mut ops)),
                        fp.add(a, b, &mut Ops::default())
                    );
                    assert_eq!(
                        mont.from_mont(mont.sub(ma, mb, &mut ops)),
                        fp.sub(a, b, &mut Ops::default())
                    );
                    assert_eq!(
                        mont.from_mont(mont.mul(ma, mb, &mut ops)),
                        fp.mul(a, b, &mut Ops::default())
                    );
                }
                assert_eq!(
                    mont.from_mont(mont.neg(ma, &mut ops)),
                    fp.neg(a, &mut Ops::default())
                );
                assert_eq!(
                    mont.from_mont(mont.square(ma, &mut ops)),
                    fp.mul(a, a, &mut Ops::default())
                );
            }

            // Test Montgomery's trick batched inversion across >256 elements (exercises multi-block).
            let mut inputs = Vec::new();
            for k in 1..=300u64 {
                let v = (k * 17) % p;
                inputs.push(mont.to_mont(if v == 0 { 1 } else { v }));
            }
            let mut batch_ops = Ops::default();
            let invs = mont.batch_inv(&inputs, &mut batch_ops).unwrap();
            assert_eq!(batch_ops.invs, 2); // 300 elements -> 2 blocks of 256
            for (&x, &inv_x) in inputs.iter().zip(&invs) {
                assert_eq!(mont.from_mont(mont.mul(x, inv_x, &mut ops)), 1);
            }
        }
    }

    #[test]
    fn dense_linear_algebra_mod_n_and_pivot_certificate() {
        // Solve 3x3 full-rank system mod 73 with an extra redundant row.
        let n = 73u64;
        let rows = vec![
            (vec![1i64, 2, 0], 10u64),
            (vec![0i64, 1, -1], 5u64),
            (vec![1i64, 3, -1], 15u64), // sum of row 0 and row 1 (dependent)
            (vec![2i64, -1, 3], 41u64),
        ];
        let mut ops = Ops::default();
        let sol = solve_linear_mod_n(3, n, &rows, &mut ops).unwrap();
        assert_eq!(sol.rank, 3);
        assert_eq!(sol.pivot_rows.len(), 3);
        let logs = sol.logs.as_ref().unwrap();
        assert!(verify_linear_certificate(3, n, &rows, &sol.pivot_rows, logs));
        for (coeffs, rhs) in &rows {
            let mut acc = 0u128;
            for (&c, &l) in coeffs.iter().zip(logs) {
                let cm = c.rem_euclid(n as i64) as u128;
                acc = (acc + cm * l as u128) % n as u128;
            }
            assert_eq!(acc as u64, *rhs);
        }
    }

    #[test]
    fn pollard_rho_solves_arbitrary_coordinate_targets_generic_and_cm() {
        let find_point = |c: Curve| -> Point {
            let mut ops = Ops::default();
            for x in 0..c.fp.p {
                let x2 = c.fp.mul(x, x, &mut ops);
                let rhs = c.fp.add(
                    c.fp.add(c.fp.mul(x2, x, &mut ops), c.fp.mul(c.a, x, &mut ops), &mut ops),
                    c.b,
                    &mut ops,
                );
                if let Some(y) = c.fp.sqrt(rhs, &mut ops) {
                    if y != 0 {
                        let pt = Point::Affine { x, y: y.min(c.fp.p - y) };
                        if c.contains(pt) {
                            return pt;
                        }
                    }
                }
            }
            panic!("no affine point found");
        };

        // Generic non-CM prime-order curve: y^2 = x^3 + x + 24 over F_67, #E = 71.
        let curve_gen = Curve::new(67, 1, 24).unwrap();
        let g_gen = find_point(curve_gen);
        let d_gen = 47u64;
        let q_gen = scalar_mul_affine(curve_gen, d_gen, g_gen, &mut Ops::default());
        let res_gen = pollard_rho_solve(curve_gen, 71, g_gen, q_gen, RhoSymmetry::NegationOnly, 42)
            .unwrap();
        assert_eq!(res_gen.log, d_gen);
        assert_eq!(
            scalar_mul_affine(curve_gen, res_gen.log, g_gen, &mut Ops::default()),
            q_gen
        );
        assert!(verify_rho_witness(curve_gen, 71, g_gen, q_gen, &res_gen));

        // CM j=0 prime-order curve: y^2 = x^3 + 2 over F_67, #E = 73, omega = 29 (29^3 = 1 mod 67).
        let curve_cm = Curve::new(67, 0, 2).unwrap();
        let g_cm = find_point(curve_cm);
        let Point::Affine { x: gx, y: gy } = g_cm else { unreachable!() };
        let omega_g = Point::Affine {
            x: (29 * gx) % 67,
            y: gy,
        };
        let lam = if scalar_mul_affine(curve_cm, 8, g_cm, &mut Ops::default()) == omega_g {
            8
        } else {
            64
        };
        let d_cm = 53u64;
        let q_cm = scalar_mul_affine(curve_cm, d_cm, g_cm, &mut Ops::default());
        let res_cm = pollard_rho_solve(
            curve_cm,
            73,
            g_cm,
            q_cm,
            RhoSymmetry::CmJ0 {
                zeta3: 29,
                lambda: lam,
            },
            42,
        )
        .unwrap();
        assert_eq!(res_cm.log, d_cm);
        assert!(verify_rho_witness(curve_cm, 73, g_cm, q_cm, &res_cm));
    }
}

/// 1-limb Montgomery CIOS prime field for odd primes `3 <= p < 2^63`.
/// Every stored element is canonical in `[0, p)` in Montgomery form `a * R mod p`
/// where `R = 2^64 mod p`, so field equality is direct `u64` equality.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MontFp {
    pub p: u64,
    /// `-p^{-1} mod 2^64`
    pub inv_neg: u64,
    /// `R mod p = 2^64 mod p`
    pub r_mod_p: u64,
    /// `R^2 mod p = 2^128 mod p`
    pub r2_mod_p: u64,
}

impl MontFp {
    pub fn new(p: u64) -> Result<Self, String> {
        if p < 3 || p % 2 == 0 || p >= (1u64 << 63) {
            return Err("MontFp requires an odd prime 3 <= p < 2^63".to_string());
        }
        // Newton's method for p^{-1} mod 2^64.
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(inv)));
        }
        let inv_neg = inv.wrapping_neg();
        let r_mod_p = ((1u128 << 64) % p as u128) as u64;
        let r2_mod_p = ((r_mod_p as u128 * r_mod_p as u128) % p as u128) as u64;
        Ok(Self {
            p,
            inv_neg,
            r_mod_p,
            r2_mod_p,
        })
    }

    #[inline]
    fn reduce(self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.inv_neg);
        let (sum, carry) = t.overflowing_add(m as u128 * self.p as u128);
        let mut u = (sum >> 64) as u64;
        if carry || u >= self.p {
            u = u.wrapping_sub(self.p);
        }
        u
    }

    #[inline]
    pub fn to_mont(self, a: u64) -> u64 {
        self.reduce((a % self.p) as u128 * self.r2_mod_p as u128)
    }

    #[inline]
    pub fn from_mont(self, a: u64) -> u64 {
        self.reduce(a as u128)
    }

    #[inline]
    pub fn one(self) -> u64 {
        self.r_mod_p
    }

    #[inline]
    pub fn add(self, a: u64, b: u64, ops: &mut Ops) -> u64 {
        ops.adds += 1;
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(self, a: u64, b: u64, ops: &mut Ops) -> u64 {
        ops.adds += 1;
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    pub fn neg(self, a: u64, ops: &mut Ops) -> u64 {
        ops.adds += 1;
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn double(self, a: u64, ops: &mut Ops) -> u64 {
        self.add(a, a, ops)
    }

    #[inline]
    pub fn mul(self, a: u64, b: u64, ops: &mut Ops) -> u64 {
        ops.muls += 1;
        self.reduce(a as u128 * b as u128)
    }

    #[inline]
    pub fn square(self, a: u64, ops: &mut Ops) -> u64 {
        ops.muls += 1;
        self.reduce(a as u128 * a as u128)
    }

    pub fn inv(self, a: u64, ops: &mut Ops) -> Option<u64> {
        if a == 0 {
            return None;
        }
        ops.invs += 1;
        let std = self.from_mont(a);
        Some(self.to_mont(raw_pow(std, self.p - 2, self.p)))
    }

    /// Montgomery's trick batched inversion in blocks of 256: `3M` per element
    /// plus `1I` per block of up to 256 elements.
    pub fn batch_inv(self, inputs: &[u64], ops: &mut Ops) -> Option<Vec<u64>> {
        const BLOCK: usize = 256;
        let mut out = vec![0u64; inputs.len()];
        let mut prefix = Vec::with_capacity(BLOCK);
        for (chunk_idx, chunk) in inputs.chunks(BLOCK).enumerate() {
            let offset = chunk_idx * BLOCK;
            prefix.clear();
            let mut acc = self.one();
            for &x in chunk {
                if x == 0 {
                    return None;
                }
                prefix.push(acc);
                acc = self.mul(acc, x, ops);
            }
            let mut inv_acc = self.inv(acc, ops)?;
            for i in (0..chunk.len()).rev() {
                out[offset + i] = self.mul(inv_acc, prefix[i], ops);
                inv_acc = self.mul(inv_acc, chunk[i], ops);
            }
        }
        Some(out)
    }
}

/// Scalar multiplication on affine points (counted).
pub fn scalar_mul_affine(curve: Curve, mut k: u64, mut base: Point, ops: &mut Ops) -> Point {
    let mut acc = Point::Infinity;
    while k != 0 {
        if k & 1 == 1 {
            acc = curve.add(acc, base, ops);
        }
        base = curve.add(base, base, ops);
        k >>= 1;
    }
    acc
}

/// Result of dense Gauss-Jordan elimination over `F_N`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LinearAlgebraResult {
    pub rank: usize,
    pub pivot_rows: Vec<usize>,
    pub logs: Option<Vec<u64>>,
}

/// Dense Gauss-Jordan elimination mod prime `n` using `u128` arithmetic.
/// Returns the exact matrix rank, the pivot row indices `Pi`, and the solution
/// vector when `rank == cols`.
pub fn solve_linear_mod_n(
    cols: usize,
    n: u64,
    rows: &[(Vec<i64>, u64)],
    ops: &mut Ops,
) -> Result<LinearAlgebraResult, String> {
    if n < 3 || n % 2 == 0 {
        return Err("group order n must be an odd prime".to_string());
    }
    let m = rows.len();
    let mut mat: Vec<Vec<u64>> = Vec::with_capacity(m);
    let mut rhs: Vec<u64> = Vec::with_capacity(m);
    let mut orig_idx: Vec<usize> = (0..m).collect();
    for (coeffs, b) in rows {
        if coeffs.len() != cols {
            return Err("row width does not match factor-base size".to_string());
        }
        mat.push(
            coeffs
                .iter()
                .map(|&c| c.rem_euclid(n as i64) as u64)
                .collect(),
        );
        rhs.push(b % n);
    }

    let mut pivot_rows = Vec::new();
    let mut r = 0usize;
    for col in 0..cols {
        let Some(piv) = (r..m).find(|&i| mat[i][col] != 0) else {
            continue;
        };
        mat.swap(r, piv);
        rhs.swap(r, piv);
        orig_idx.swap(r, piv);
        pivot_rows.push(orig_idx[r]);

        ops.invs += 1;
        let inv = raw_pow(mat[r][col], n - 2, n);
        for j in col..cols {
            ops.muls += 1;
            mat[r][j] = raw_mul(mat[r][j], inv, n);
        }
        ops.muls += 1;
        rhs[r] = raw_mul(rhs[r], inv, n);

        for i in 0..m {
            if i == r || mat[i][col] == 0 {
                continue;
            }
            let factor = mat[i][col];
            mat[i][col] = 0;
            for j in (col + 1)..cols {
                if mat[r][j] != 0 {
                    ops.muls += 1;
                    ops.adds += 1;
                    let prod = raw_mul(factor, mat[r][j], n);
                    mat[i][j] = if mat[i][j] >= prod {
                        mat[i][j] - prod
                    } else {
                        mat[i][j] + n - prod
                    };
                }
            }
            ops.muls += 1;
            ops.adds += 1;
            let prod = raw_mul(factor, rhs[r], n);
            rhs[i] = if rhs[i] >= prod {
                rhs[i] - prod
            } else {
                rhs[i] + n - prod
            };
        }
        r += 1;
        if r == m {
            break;
        }
    }

    let logs = if r == cols {
        Some(rhs[..cols].to_vec())
    } else {
        None
    };
    Ok(LinearAlgebraResult {
        rank: r,
        pivot_rows,
        logs,
    })
}

/// Independent replay check of a pivot-set certificate `Pi` and solution `logs`:
/// re-eliminates `A_Pi` from scratch to verify invertibility and checks every
/// pivot equation `A_Pi * logs == b_Pi (mod n)`.
pub fn verify_linear_certificate(
    cols: usize,
    n: u64,
    rows: &[(Vec<i64>, u64)],
    pivot_rows: &[usize],
    logs: &[u64],
) -> bool {
    if pivot_rows.len() != cols || logs.len() != cols {
        return false;
    }
    let mut sub = Vec::with_capacity(cols);
    for &idx in pivot_rows {
        let Some(row) = rows.get(idx) else {
            return false;
        };
        sub.push(row.clone());
    }
    let Ok(replayed) = solve_linear_mod_n(cols, n, &sub, &mut Ops::default()) else {
        return false;
    };
    replayed.rank == cols && replayed.logs.as_deref() == Some(logs)
}

/// Symmetry modifier for matched same-target Pollard rho (symmetry-parity rule).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RhoSymmetry {
    NegationOnly,
    /// `j = 0` (`a = 0`, `3 | p - 1`): `(x, y) -> (zeta3 * x, y)` acts as
    /// scalar multiplication by `lambda` mod `N`.
    CmJ0 { zeta3: u64, lambda: u64 },
    /// `j = 1728` (`b = 0`, `4 | p - 1`): `(x, y) -> (-x, i_root * y)` acts as
    /// scalar multiplication by `lambda` mod `N`.
    CmJ1728 { i_root: u64, lambda: u64 },
}

/// Verifiable collision witness from Pollard rho.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RhoWitness {
    pub a1: u64,
    pub b1: u64,
    pub a2: u64,
    pub b2: u64,
    /// Effective scalar multiplier `m` such that `(a1*P + b1*Q) == m*(a2*P + b2*Q)`.
    pub symmetry_scalar: u64,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RhoResult {
    pub log: u64,
    pub steps: u64,
    pub distinguished_points: usize,
    pub two_cycle_escapes: u64,
    pub ops: Ops,
    pub witness: RhoWitness,
}

fn canonicalize_rho_point(
    curve: Curve,
    order: u64,
    pt: Point,
    symmetry: RhoSymmetry,
    ops: &mut Ops,
) -> (Point, u64) {
    let Point::Affine { x, y } = pt else {
        return (Point::Infinity, 1);
    };
    let p = curve.fp.p;
    let mut best = (x, y);
    let mut best_scalar = 1u64;

    let mut consider = |cx: u64, cy: u64, s: u64| {
        if (cx, cy) < best {
            best = (cx, cy);
            best_scalar = s;
        }
    };

    // Negation: -1 mod order.
    let neg_y = if y == 0 { 0 } else { p - y };
    consider(x, neg_y, order - 1);

    match symmetry {
        RhoSymmetry::NegationOnly => {}
        RhoSymmetry::CmJ0 { zeta3, lambda } => {
            let x1 = curve.fp.mul(x, zeta3, ops);
            let x2 = curve.fp.mul(x1, zeta3, ops);
            let lam2 = raw_mul(lambda, lambda, order);
            consider(x1, y, lambda);
            consider(x1, neg_y, order - lambda);
            consider(x2, y, lam2);
            consider(x2, neg_y, order - lam2);
        }
        RhoSymmetry::CmJ1728 { i_root, lambda } => {
            let neg_x = if x == 0 { 0 } else { p - x };
            let iy = curve.fp.mul(y, i_root, ops);
            let neg_iy = if iy == 0 { 0 } else { p - iy };
            consider(neg_x, iy, lambda);
            consider(neg_x, neg_iy, order - lambda);
        }
    }

    (
        Point::Affine {
            x: best.0,
            y: best.1,
        },
        best_scalar,
    )
}

/// Matched same-target automorphism-aware Pollard rho (`A4` / `B3`).
/// Receives `Q` strictly as curve coordinates; never accesses the discrete log.
/// Uses an `r = 32` adding walk with canonical negation (plus optional CM
/// automorphism), 2-cycle escape, distinguished points, and exact op counting.
pub fn pollard_rho_solve(
    curve: Curve,
    order: u64,
    generator: Point,
    target: Point,
    symmetry: RhoSymmetry,
    seed: u64,
) -> Result<RhoResult, String> {
    if !curve.contains(generator) || !curve.contains(target) {
        return Err("generator or target is not on the curve".to_string());
    }
    let mut ops = Ops::default();
    // Deterministic splitmix64 PRNG for the r=32 walk table and starting points.
    let mut state = seed ^ 0x9e37_79b9_7f4a_7c15;
    let mut next_u64 = || {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    };

    const R: usize = 32;
    let mut step_pts = [Point::Infinity; R];
    let mut step_a = [0u64; R];
    let mut step_b = [0u64; R];
    for j in 0..R {
        let a = 1 + (next_u64() % (order - 1));
        let b = 1 + (next_u64() % (order - 1));
        let pa = scalar_mul_affine(curve, a, generator, &mut ops);
        let qb = scalar_mul_affine(curve, b, target, &mut ops);
        step_pts[j] = curve.add(pa, qb, &mut ops);
        step_a[j] = a;
        step_b[j] = b;
    }

    // Distinguished-point mask: ~2^{-ceil(b/4)} for larger curves, 0 (every point) for tiny curves.
    let bits = 64 - order.leading_zeros();
    let dp_bits = if bits <= 12 { 0 } else { ((bits + 3) / 4).saturating_sub(2).min(12) };
    let dp_mask = if dp_bits == 0 {
        0u64
    } else {
        (1u64 << dp_bits) - 1
    };

    let mut table = std::collections::BTreeMap::<(u64, u64), (u64, u64)>::new();
    let mut total_steps = 0u64;
    let mut two_cycle_escapes = 0u64;
    let max_steps = (order as f64).sqrt().ceil() as u64 * 64 + 10_000;

    for _restart in 0..256 {
        let mut a = 1 + (next_u64() % (order - 1));
        let mut b = 1 + (next_u64() % (order - 1));
        let pa = scalar_mul_affine(curve, a, generator, &mut ops);
        let qb = scalar_mul_affine(curve, b, target, &mut ops);
        let mut cur = curve.add(pa, qb, &mut ops);
        let mut prev_x = u64::MAX;

        let walk_cap = ((order as f64).sqrt().ceil() as u64 * 8 + 256).min(max_steps);
        for _ in 0..walk_cap {
            if total_steps >= max_steps {
                return Err("Pollard rho exceeded step budget".to_string());
            }
            let (canon, sym_s) = canonicalize_rho_point(curve, order, cur, symmetry, &mut ops);
            cur = canon;
            a = raw_mul(a, sym_s, order);
            b = raw_mul(b, sym_s, order);

            let Point::Affine { x, y } = cur else {
                // Hit O directly: a*P + b*Q = O -> d = -a/b mod order.
                if b != 0 {
                    let inv_b = raw_pow(b, order - 2, order);
                    let log = raw_mul((order - a) % order, inv_b, order);
                    return Ok(RhoResult {
                        log,
                        steps: total_steps,
                        distinguished_points: table.len(),
                        two_cycle_escapes,
                        ops,
                        witness: RhoWitness {
                            a1: a,
                            b1: b,
                            a2: 0,
                            b2: 0,
                            symmetry_scalar: 1,
                        },
                    });
                }
                break;
            };

            if (x & dp_mask) == 0 {
                if let Some(&(a0, b0)) = table.get(&(x, y)) {
                    let db = if b >= b0 { b - b0 } else { b + order - b0 };
                    if db != 0 {
                        let da = if a0 >= a { a0 - a } else { a0 + order - a };
                        let inv_db = raw_pow(db, order - 2, order);
                        let log = raw_mul(da, inv_db, order);
                        // Verify candidate against target (symmetry canonicalization ensures exact match).
                        if scalar_mul_affine(curve, log, generator, &mut ops) == target {
                            return Ok(RhoResult {
                                log,
                                steps: total_steps,
                                distinguished_points: table.len(),
                                two_cycle_escapes,
                                ops,
                                witness: RhoWitness {
                                    a1: a,
                                    b1: b,
                                    a2: a0,
                                    b2: b0,
                                    symmetry_scalar: 1,
                                },
                            });
                        }
                    }
                    // Fruitless collision -> restart walk.
                    break;
                }
                table.insert((x, y), (a, b));
            }

            let mut idx = (x as usize) % R;
            let next_pt = curve.add(cur, step_pts[idx], &mut ops);
            total_steps += 1;
            if let Point::Affine { x: nx, .. } = next_pt {
                if nx == prev_x {
                    // 2-cycle escape: double instead of adding step_pts[idx].
                    two_cycle_escapes += 1;
                    idx = (idx + 1) % R;
                    cur = curve.add(cur, step_pts[idx], &mut ops);
                    total_steps += 1;
                    a = (a + step_a[idx]) % order;
                    b = (b + step_b[idx]) % order;
                    prev_x = x;
                    continue;
                }
            }
            prev_x = x;
            cur = next_pt;
            a = (a + step_a[idx]) % order;
            b = (b + step_b[idx]) % order;
        }
    }
    Err("Pollard rho failed to find a non-trivial collision".to_string())
}

/// Independently verify a Pollard rho witness `(a1, b1), (a2, b2)` and `log`.
pub fn verify_rho_witness(
    curve: Curve,
    order: u64,
    generator: Point,
    target: Point,
    result: &RhoResult,
) -> bool {
    let mut ops = Ops::default();
    if scalar_mul_affine(curve, result.log % order, generator, &mut ops) != target {
        return false;
    }
    let w = result.witness;
    let lhs = curve.add(
        scalar_mul_affine(curve, w.a1 % order, generator, &mut ops),
        scalar_mul_affine(curve, w.b1 % order, target, &mut ops),
        &mut ops,
    );
    let rhs_raw = curve.add(
        scalar_mul_affine(curve, w.a2 % order, generator, &mut ops),
        scalar_mul_affine(curve, w.b2 % order, target, &mut ops),
        &mut ops,
    );
    let rhs = scalar_mul_affine(curve, w.symmetry_scalar % order, rhs_raw, &mut ops);
    lhs == rhs
}
