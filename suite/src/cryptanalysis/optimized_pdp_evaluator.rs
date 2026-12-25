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

// ===========================================================================
// Multi-limb Montgomery CIOS arithmetic (`MontFpN<const L: usize>`, L in {1,2,4})
// ===========================================================================

/// Explicit raw operation ledger for multi-limb Montgomery evaluators.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MultiOps {
    pub m: u64,
    pub s: u64,
    pub a: u64,
    pub i: u64,
    pub e: u64,
}

impl MultiOps {
    pub fn merge(&mut self, other: Self) {
        self.m += other.m;
        self.s += other.s;
        self.a += other.a;
        self.i += other.i;
        self.e += other.e;
    }

    pub fn total(self) -> u64 {
        self.m + self.s + self.a + self.i + self.e
    }
}

/// Generic `L`-limb Montgomery CIOS prime field (`L in {1, 2, 4}`, little-endian
/// `u64` limbs). Every element is stored in canonical reduced form `[0, p)` so
/// field equality is exact `[u64; L]` limb equality. Supports full-width primes
/// including `secp256k1` (`2^256 - 2^32 - 977`) and NIST P-256.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MontFpN<const L: usize> {
    pub modulus: [u64; L],
    /// `-p[0]^{-1} mod 2^64`
    pub inv_neg: u64,
    /// `R mod p = 2^{64L} mod p`
    pub r_mod_p: [u64; L],
    /// `R^2 mod p = 2^{128L} mod p`
    pub r2_mod_p: [u64; L],
}

#[inline]
fn limbs_ge<const L: usize>(a: &[u64; L], b: &[u64; L]) -> bool {
    for idx in (0..L).rev() {
        if a[idx] != b[idx] {
            return a[idx] > b[idx];
        }
    }
    true
}

#[inline]
fn limbs_add<const L: usize>(a: &[u64; L], b: &[u64; L]) -> ([u64; L], bool) {
    let mut out = [0u64; L];
    let mut carry = 0u128;
    for idx in 0..L {
        let sum = a[idx] as u128 + b[idx] as u128 + carry;
        out[idx] = sum as u64;
        carry = sum >> 64;
    }
    (out, carry != 0)
}

#[inline]
fn limbs_sub<const L: usize>(a: &[u64; L], b: &[u64; L]) -> ([u64; L], bool) {
    let mut out = [0u64; L];
    let mut borrow = 0u128;
    for idx in 0..L {
        let ai = a[idx] as u128;
        let bi = b[idx] as u128 + borrow;
        if ai >= bi {
            out[idx] = (ai - bi) as u64;
            borrow = 0;
        } else {
            out[idx] = ((1u128 << 64) + ai - bi) as u64;
            borrow = 1;
        }
    }
    (out, borrow != 0)
}

impl<const L: usize> MontFpN<L> {
    pub fn new(modulus: [u64; L]) -> Result<Self, String> {
        if L == 0 || L > 4 {
            return Err("MontFpN supports 1 <= L <= 4 limbs".to_string());
        }
        if modulus[0] & 1 == 0 {
            return Err("MontFpN modulus must be odd".to_string());
        }
        let is_lt_3 = modulus.iter().skip(1).all(|&w| w == 0) && modulus[0] < 3;
        if is_lt_3 {
            return Err("MontFpN modulus must be >= 3".to_string());
        }
        let mut inv = 1u64;
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(modulus[0].wrapping_mul(inv)));
        }
        let inv_neg = inv.wrapping_neg();

        // Compute R = 2^{64L} mod p by repeated doubling from 1.
        let mut r_mod_p = [0u64; L];
        r_mod_p[0] = 1;
        for _ in 0..(64 * L) {
            let (dbl, carry) = limbs_add(&r_mod_p, &r_mod_p);
            r_mod_p = if carry || limbs_ge(&dbl, &modulus) {
                limbs_sub(&dbl, &modulus).0
            } else {
                dbl
            };
        }
        let mut r2_mod_p = r_mod_p;
        for _ in 0..(64 * L) {
            let (dbl, carry) = limbs_add(&r2_mod_p, &r2_mod_p);
            r2_mod_p = if carry || limbs_ge(&dbl, &modulus) {
                limbs_sub(&dbl, &modulus).0
            } else {
                dbl
            };
        }

        Ok(Self {
            modulus,
            inv_neg,
            r_mod_p,
            r2_mod_p,
        })
    }

    /// Standard secp256k1 prime `p = 2^256 - 2^32 - 977` (`L = 4`).
    pub fn secp256k1() -> MontFpN<4> {
        MontFpN::<4>::new([
            0xffff_fffe_ffff_fc2f,
            0xffff_ffff_ffff_ffff,
            0xffff_ffff_ffff_ffff,
            0xffff_ffff_ffff_ffff,
        ])
        .unwrap()
    }

    /// Standard NIST P-256 prime `p = 2^256 - 2^224 + 2^192 + 2^96 - 1` (`L = 4`).
    pub fn nist_p256() -> MontFpN<4> {
        MontFpN::<4>::new([
            0xffff_ffff_ffff_ffff,
            0x0000_0000_ffff_ffff,
            0x0000_0000_0000_0000,
            0xffff_ffff_0000_0001,
        ])
        .unwrap()
    }

    /// 128-bit prime `p = 2^127 - 1` (Mersenne prime, `L = 2`).
    pub fn prime_127() -> MontFpN<2> {
        MontFpN::<2>::new([0xffff_ffff_ffff_ffff, 0x7fff_ffff_ffff_ffff]).unwrap()
    }

    #[inline]
    pub fn zero(self) -> [u64; L] {
        [0u64; L]
    }

    #[inline]
    pub fn one(self) -> [u64; L] {
        self.r_mod_p
    }

    /// Coarsely Integrated Operand Scanning (CIOS) Montgomery product `a * b * R^{-1} mod p`.
    #[inline]
    fn cios_mul_raw(self, a: &[u64; L], b: &[u64; L]) -> [u64; L] {
        // Stack buffer of length 6 handles all L <= 4 (L + 2 <= 6) without heap allocation.
        let mut t = [0u64; 6];
        for i in 0..L {
            let mut carry = 0u128;
            let ai = a[i] as u128;
            for j in 0..L {
                let prod = t[j] as u128 + ai * b[j] as u128 + carry;
                t[j] = prod as u64;
                carry = prod >> 64;
            }
            let sum = t[L] as u128 + carry;
            t[L] = sum as u64;
            t[L + 1] = (sum >> 64) as u64;

            let m = t[0].wrapping_mul(self.inv_neg) as u128;
            let mut carry = (t[0] as u128 + m * self.modulus[0] as u128) >> 64;
            for j in 1..L {
                let prod = t[j] as u128 + m * self.modulus[j] as u128 + carry;
                t[j - 1] = prod as u64;
                carry = prod >> 64;
            }
            let sum = t[L] as u128 + carry;
            t[L - 1] = sum as u64;
            t[L] = t[L + 1] + (sum >> 64) as u64;
        }
        let mut out = [0u64; L];
        out.copy_from_slice(&t[..L]);
        if t[L] != 0 || limbs_ge(&out, &self.modulus) {
            limbs_sub(&out, &self.modulus).0
        } else {
            out
        }
    }

    pub fn to_mont(self, mut a: [u64; L]) -> [u64; L] {
        while limbs_ge(&a, &self.modulus) {
            a = limbs_sub(&a, &self.modulus).0;
        }
        self.cios_mul_raw(&a, &self.r2_mod_p)
    }

    pub fn from_mont(self, a: [u64; L]) -> [u64; L] {
        let mut one_std = [0u64; L];
        one_std[0] = 1;
        self.cios_mul_raw(&a, &one_std)
    }

    pub fn from_u64(self, v: u64) -> [u64; L] {
        let mut limbs = [0u64; L];
        limbs[0] = v;
        self.to_mont(limbs)
    }

    #[inline]
    pub fn add(self, a: [u64; L], b: [u64; L], ops: &mut MultiOps) -> [u64; L] {
        ops.a += 1;
        let (sum, carry) = limbs_add(&a, &b);
        if carry || limbs_ge(&sum, &self.modulus) {
            limbs_sub(&sum, &self.modulus).0
        } else {
            sum
        }
    }

    #[inline]
    pub fn sub(self, a: [u64; L], b: [u64; L], ops: &mut MultiOps) -> [u64; L] {
        ops.a += 1;
        let (diff, borrow) = limbs_sub(&a, &b);
        if borrow {
            limbs_add(&diff, &self.modulus).0
        } else {
            diff
        }
    }

    #[inline]
    pub fn neg(self, a: [u64; L], ops: &mut MultiOps) -> [u64; L] {
        ops.a += 1;
        if a == [0u64; L] {
            a
        } else {
            limbs_sub(&self.modulus, &a).0
        }
    }

    #[inline]
    pub fn double(self, a: [u64; L], ops: &mut MultiOps) -> [u64; L] {
        self.add(a, a, ops)
    }

    #[inline]
    pub fn mul(self, a: [u64; L], b: [u64; L], ops: &mut MultiOps) -> [u64; L] {
        ops.m += 1;
        self.cios_mul_raw(&a, &b)
    }

    #[inline]
    pub fn square(self, a: [u64; L], ops: &mut MultiOps) -> [u64; L] {
        ops.s += 1;
        self.cios_mul_raw(&a, &a)
    }

    #[inline]
    pub fn equal(self, a: [u64; L], b: [u64; L], ops: &mut MultiOps) -> bool {
        ops.e += 1;
        a == b
    }

    /// 4-way lane-interleaved CIOS Montgomery product: computes
    /// `[a0*b0, a1*b1, a2*b2, a3*b3] * R^{-1} mod p` simultaneously so the CPU
    /// pipeline / auto-vectorizer can overlap independent `u128` multiplies.
    #[inline]
    pub fn mul_4way(
        self,
        a: [[u64; L]; 4],
        b: [[u64; L]; 4],
        ops: &mut MultiOps,
    ) -> [[u64; L]; 4] {
        ops.m += 4;
        let mut t = [[0u64; 6]; 4];
        for i in 0..L {
            for lane in 0..4 {
                let mut carry = 0u128;
                let ai = a[lane][i] as u128;
                for j in 0..L {
                    let prod = t[lane][j] as u128 + ai * b[lane][j] as u128 + carry;
                    t[lane][j] = prod as u64;
                    carry = prod >> 64;
                }
                let sum = t[lane][L] as u128 + carry;
                t[lane][L] = sum as u64;
                t[lane][L + 1] = (sum >> 64) as u64;
            }
            for lane in 0..4 {
                let m = t[lane][0].wrapping_mul(self.inv_neg) as u128;
                let mut carry = (t[lane][0] as u128 + m * self.modulus[0] as u128) >> 64;
                for j in 1..L {
                    let prod = t[lane][j] as u128 + m * self.modulus[j] as u128 + carry;
                    t[lane][j - 1] = prod as u64;
                    carry = prod >> 64;
                }
                let sum = t[lane][L] as u128 + carry;
                t[lane][L - 1] = sum as u64;
                t[lane][L] = t[lane][L + 1] + (sum >> 64) as u64;
            }
        }
        let mut out = [[0u64; L]; 4];
        for lane in 0..4 {
            out[lane].copy_from_slice(&t[lane][..L]);
            if t[lane][L] != 0 || limbs_ge(&out[lane], &self.modulus) {
                out[lane] = limbs_sub(&out[lane], &self.modulus).0;
            }
        }
        out
    }

    /// Fermat inversion `a^{p-2} mod p`. Charged as `1I` without double-counting
    /// internal squarings/multiplications.
    pub fn inv(self, a: [u64; L], ops: &mut MultiOps) -> Option<[u64; L]> {
        if a == [0u64; L] {
            return None;
        }
        ops.i += 1;
        let mut two = [0u64; L];
        two[0] = 2;
        let exp = limbs_sub(&self.modulus, &two).0;
        let mut acc = self.one();
        let mut base = a;
        for limb in exp {
            for bit in 0..64 {
                if (limb >> bit) & 1 == 1 {
                    acc = self.cios_mul_raw(&acc, &base);
                }
                base = self.cios_mul_raw(&base, &base);
            }
        }
        Some(acc)
    }

    /// Montgomery's trick batched inversion in blocks of 256: `3M` per element
    /// plus `1I` per block of up to 256 elements.
    pub fn batch_inv(self, inputs: &[[u64; L]], ops: &mut MultiOps) -> Option<Vec<[u64; L]>> {
        const BLOCK: usize = 256;
        let mut out = vec![[0u64; L]; inputs.len()];
        let mut prefix = Vec::with_capacity(BLOCK);
        for (chunk_idx, chunk) in inputs.chunks(BLOCK).enumerate() {
            let offset = chunk_idx * BLOCK;
            prefix.clear();
            let mut acc = self.one();
            for &x in chunk {
                if x == [0u64; L] {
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

/// Multi-limb `S_3(x1, x2, X) = a2*X^2 + a1*X + a0` coefficients in Montgomery form.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MontS3<const L: usize> {
    pub a2: [u64; L],
    pub a1: [u64; L],
    pub a0: [u64; L],
}

/// Exact Table 1 `S_3` schedule (`3M + 2S + 8A`) on `MontFpN<L>`.
pub fn s3_mont<const L: usize>(
    fp: MontFpN<L>,
    curve_a: [u64; L],
    four_b: [u64; L],
    x1: [u64; L],
    x2: [u64; L],
    ops: &mut MultiOps,
) -> MontS3<L> {
    let m = fp.mul(x1, x2, ops);
    let sum = fp.add(x1, x2, ops);
    let diff = fp.sub(x1, x2, ops);
    let a2 = fp.square(diff, ops);
    let ma = fp.add(m, curve_a, ops);
    let sm = fp.mul(sum, ma, ops);
    let a1 = fp.neg(fp.add(fp.double(sm, ops), four_b, ops), ops);
    let m_minus_a = fp.sub(m, curve_a, ops);
    let a0 = fp.sub(fp.square(m_minus_a, ops), fp.mul(four_b, sum, ops), ops);
    MontS3 { a2, a1, a0 }
}

/// Exact Table 1 formal quadratic resultant (`7M + 1S + 4A`) on `MontFpN<L>`.
pub fn resultant_mont<const L: usize>(
    fp: MontFpN<L>,
    a: MontS3<L>,
    b: MontS3<L>,
    ops: &mut MultiOps,
) -> [u64; L] {
    let p = fp.sub(fp.mul(a.a2, b.a0, ops), fp.mul(a.a0, b.a2, ops), ops);
    let q = fp.sub(fp.mul(a.a2, b.a1, ops), fp.mul(a.a1, b.a2, ops), ops);
    let w = fp.sub(fp.mul(a.a1, b.a0, ops), fp.mul(a.a0, b.a1, ops), ops);
    fp.sub(fp.square(p, ops), fp.mul(q, w, ops), ops)
}

/// Exact Table 1 per-target `b_2(t), b_1(t), b_0(t)` quadratics (`2M + 1S + 12A`) on `MontFpN<L>`.
pub fn b_polynomials_mont<const L: usize>(
    fp: MontFpN<L>,
    curve_a: [u64; L],
    curve_b: [u64; L],
    a_sq: [u64; L],
    x_r: [u64; L],
    ops: &mut MultiOps,
) -> ([[u64; L]; 3], [[u64; L]; 3], [[u64; L]; 3]) {
    let one = fp.one();
    let x2 = fp.square(x_r, ops);
    let neg_2x = fp.neg(fp.double(x_r, ops), ops);
    let two_b = fp.double(curve_b, ops);
    let four_b = fp.double(two_b, ops);
    let ax = fp.mul(curve_a, x_r, ops);
    let neg_2ax_4b = fp.neg(fp.add(fp.double(ax, ops), four_b, ops), ops);
    let b1_1 = fp.neg(fp.double(fp.add(x2, curve_a, ops), ops), ops);
    let b0_0 = fp.sub(a_sq, fp.mul(four_b, x_r, ops), ops);
    let b2 = [x2, neg_2x, one];
    let b1 = [neg_2ax_4b, b1_1, neg_2x];
    let b0 = [b0_0, neg_2ax_4b, x2];
    (b2, b1, b0)
}

/// Exact Table 1 `A1` quartic `S_4(t)` setup (`28M + 3S + 22A`) on `MontFpN<L>`.
pub fn horner_quartic_mont<const L: usize>(
    fp: MontFpN<L>,
    a: MontS3<L>,
    b2: [[u64; L]; 3],
    b1: [[u64; L]; 3],
    b0: [[u64; L]; 3],
    ops: &mut MultiOps,
) -> [[u64; L]; 5] {
    let mut p = [fp.zero(); 3];
    let mut q = [fp.zero(); 3];
    let mut w = [fp.zero(); 3];
    for i in 0..2 {
        p[i] = fp.sub(fp.mul(a.a2, b0[i], ops), fp.mul(a.a0, b2[i], ops), ops);
        q[i] = fp.sub(fp.mul(a.a2, b1[i], ops), fp.mul(a.a1, b2[i], ops), ops);
    }
    p[2] = fp.sub(fp.mul(a.a2, b0[2], ops), a.a0, ops);
    q[2] = fp.sub(fp.mul(a.a2, b1[2], ops), a.a1, ops);
    for i in 0..3 {
        w[i] = fp.sub(fp.mul(a.a1, b0[i], ops), fp.mul(a.a0, b1[i], ops), ops);
    }
    let pp = [
        fp.square(p[0], ops),
        fp.double(fp.mul(p[0], p[1], ops), ops),
        fp.add(fp.double(fp.mul(p[0], p[2], ops), ops), fp.square(p[1], ops), ops),
        fp.double(fp.mul(p[1], p[2], ops), ops),
        fp.square(p[2], ops),
    ];
    let qw = [
        fp.mul(q[0], w[0], ops),
        fp.add(fp.mul(q[0], w[1], ops), fp.mul(q[1], w[0], ops), ops),
        fp.add(
            fp.add(fp.mul(q[0], w[2], ops), fp.mul(q[1], w[1], ops), ops),
            fp.mul(q[2], w[0], ops),
            ops,
        ),
        fp.add(fp.mul(q[1], w[2], ops), fp.mul(q[2], w[1], ops), ops),
        fp.mul(q[2], w[2], ops),
    ];
    let mut out = [fp.zero(); 5];
    for i in 0..5 {
        out[i] = fp.sub(pp[i], qw[i], ops);
    }
    out
}

/// Exact Table 1 `A1` Horner evaluation (`4M + 4A + 1E` per `t`) on `MontFpN<L>`.
#[inline]
pub fn horner_eval_quartic_mont<const L: usize>(
    fp: MontFpN<L>,
    poly: &[[u64; L]; 5],
    t: [u64; L],
    ops: &mut MultiOps,
) -> bool {
    let mut val = poly[4];
    for i in (0..4).rev() {
        val = fp.add(fp.mul(val, t, ops), poly[i], ops);
    }
    fp.equal(val, fp.zero(), ops)
}

/// Exact Table 1 `A2-proj` per G-triple check (`2M + 4E`) on `MontFpN<L>`.
#[inline]
pub fn a2_proj_triple_mont<const L: usize>(
    fp: MontFpN<L>,
    u: [[u64; L]; 2],
    v: [u64; L],
    tau: [[u64; L]; 2],
    ops: &mut MultiOps,
) -> bool {
    let rhs0 = fp.mul(tau[0], v, ops);
    let m00 = fp.equal(u[0], rhs0, ops);
    let m10 = fp.equal(u[1], rhs0, ops);
    let rhs1 = fp.mul(tau[1], v, ops);
    let m01 = fp.equal(u[0], rhs1, ops);
    let m11 = fp.equal(u[1], rhs1, ops);
    m00 || m10 || m01 || m11
}

/// Exact Table 1 `A2-aff` per G-triple check (`4E`) on `MontFpN<L>`.
#[inline]
pub fn a2_aff_triple_mont<const L: usize>(
    fp: MontFpN<L>,
    rho: [[u64; L]; 2],
    tau: [[u64; L]; 2],
    ops: &mut MultiOps,
) -> bool {
    let m00 = fp.equal(rho[0], tau[0], ops);
    let m01 = fp.equal(rho[0], tau[1], ops);
    let m10 = fp.equal(rho[1], tau[0], ops);
    let m11 = fp.equal(rho[1], tau[1], ops);
    m00 || m01 || m10 || m11
}

/// 4-way interleaved `A1` Horner evaluation (`16M + 16A + 4E` for 4 `t` values
/// = exact Table 1 `4M + 4A + 1E` per `t`). Returns a 4-bit mask of zeros.
#[inline]
pub fn horner_eval_quartic_4way_mont<const L: usize>(
    fp: MontFpN<L>,
    poly: &[[u64; L]; 5],
    ts: [[u64; L]; 4],
    ops: &mut MultiOps,
) -> u8 {
    let mut vals = [poly[4]; 4];
    for i in (0..4).rev() {
        vals = fp.mul_4way(vals, ts, ops);
        for lane in 0..4 {
            vals[lane] = fp.add(vals[lane], poly[i], ops);
        }
    }
    let zero = fp.zero();
    let mut mask = 0u8;
    for lane in 0..4 {
        if fp.equal(vals[lane], zero, ops) {
            mask |= 1u8 << lane;
        }
    }
    mask
}

/// 4-way lane-interleaved `A2-proj` evaluator (`8M + 16E` for 4 triples = exact
/// Table 1 `2M + 4E` per G-triple). Returns a 4-bit mask of matching lanes.
#[inline]
pub fn a2_proj_4way_mont<const L: usize>(
    fp: MontFpN<L>,
    u: [[u64; L]; 2],
    v: [u64; L],
    taus: [[[u64; L]; 2]; 4],
    ops: &mut MultiOps,
) -> u8 {
    let vs = [v; 4];
    let t0 = [taus[0][0], taus[1][0], taus[2][0], taus[3][0]];
    let t1 = [taus[0][1], taus[1][1], taus[2][1], taus[3][1]];
    let rhs0 = fp.mul_4way(t0, vs, ops);
    let rhs1 = fp.mul_4way(t1, vs, ops);
    let mut mask = 0u8;
    for lane in 0..4 {
        let hit = fp.equal(u[0], rhs0[lane], ops)
            | fp.equal(u[1], rhs0[lane], ops)
            | fp.equal(u[0], rhs1[lane], ops)
            | fp.equal(u[1], rhs1[lane], ops);
        if hit {
            mask |= 1u8 << lane;
        }
    }
    mask
}

/// 4-way lane-interleaved `A2-aff` evaluator (`16E` for 4 triples = exact Table 1
/// `4E` per G-triple). Returns a 4-bit mask of matching lanes.
#[inline]
pub fn a2_aff_4way_mont<const L: usize>(
    fp: MontFpN<L>,
    rho: [[u64; L]; 2],
    taus: [[[u64; L]; 2]; 4],
    ops: &mut MultiOps,
) -> u8 {
    let mut mask = 0u8;
    for lane in 0..4 {
        let hit = fp.equal(rho[0], taus[lane][0], ops)
            | fp.equal(rho[0], taus[lane][1], ops)
            | fp.equal(rho[1], taus[lane][0], ops)
            | fp.equal(rho[1], taus[lane][1], ops);
        if hit {
            mask |= 1u8 << lane;
        }
    }
    mask
}

// ===========================================================================
// Polynomial-structure evaluators & diagnostics (POLYNOMIAL_STRUCTURE.md C1-C6)
// ===========================================================================

/// C2 Eliminant report: `E_1(x_1) | f(x_1)` where `deg(E_1)` is the number of
/// distinct participating `x_1` coordinates (not the total decomposition count).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct EliminantC2Report {
    pub participating_x1: Vec<u64>,
    pub deg_e1: usize,
    pub total_relations: usize,
    pub e1_divides_f: bool,
    pub ops: Ops,
}

/// C2 evaluator: computes the participating-`x_1` eliminant `E_1(x_1) | f(x_1)`
/// via the resultant chain `Res_X(S_3(x_1, x_2, X), S_3(x_3, x_R, X))` and
/// verifies every lifted relation against the curve group law.
pub fn eliminant_c2_eval(
    curve: Curve,
    base: &FactorBase,
    target: Point,
) -> Result<EliminantC2Report, String> {
    let targets = TargetTable::new(curve, base, target)?;
    let pairs = PairTable::new(curve, base);
    let mut ops = targets.setup_ops;
    ops.merge(pairs.setup_ops);
    let report = solve_three_projective(curve, base, &targets, &pairs);
    ops.merge(report.ops);
    let mut participating = BTreeSet::new();
    for rel in &report.relations {
        for &idx in &rel.indices {
            participating.insert(base.x(idx));
        }
    }
    let fb_xs: BTreeSet<u64> = (0..base.len()).map(|i| base.x(i)).collect();
    let e1_divides_f = participating.is_subset(&fb_xs);
    let participating_x1: Vec<u64> = participating.into_iter().collect();
    Ok(EliminantC2Report {
        deg_e1: participating_x1.len(),
        participating_x1,
        total_relations: report.relations.len(),
        e1_divides_f,
        ops,
    })
}

/// C4 Pair-Symmetric / Gaudry Invariant evaluator: rewrites `S_3(x_i, x_j, X)`
/// directly in elementary symmetric invariants `(u, v) = (x_i + x_j, x_i * x_j)`
/// as `(u^2 - 4v) X^2 - 2[u(v + a) + 2b] X + (v - a)^2 - 4bu`.
pub fn s3_from_symmetric_invariants(
    curve: Curve,
    u: u64,
    v: u64,
    ops: &mut Ops,
) -> S3Coefficients {
    let f = curve.fp;
    let u2 = f.mul(u, u, ops);
    let two_v = f.add(v, v, ops);
    let four_v = f.add(two_v, two_v, ops);
    let c2 = f.sub(u2, four_v, ops);
    let v_plus_a = f.add(v, curve.a, ops);
    let uv_a = f.mul(u, v_plus_a, ops);
    let two_b = f.add(curve.b, curve.b, ops);
    let mid = f.add(uv_a, two_b, ops);
    let c1 = f.neg(f.add(mid, mid, ops), ops);
    let v_minus_a = f.sub(v, curve.a, ops);
    let four_b = f.add(two_b, two_b, ops);
    let c0 = f.sub(f.mul(v_minus_a, v_minus_a, ops), f.mul(four_b, u, ops), ops);
    S3Coefficients { c0, c1, c2 }
}

/// C5 Coset-sampled factor base `f_bin(x) = x^d - c` with `d | p - 1`, `c = r^d`,
/// returning only actual affine curve points whose x-coordinate lies in `r * mu_d`.
pub fn coset_factor_base(
    curve: Curve,
    d: u64,
    r: u64,
    ops: &mut Ops,
) -> Result<(FactorBase, u64), String> {
    let p = curve.fp.p;
    if d == 0 || (p - 1) % d != 0 {
        return Err("coset degree d must divide p - 1".to_string());
    }
    if r == 0 || r >= p {
        return Err("coset generator r must be in 1..p".to_string());
    }
    // Find primitive d-th root of unity omega mod p.
    let mut omega = 0u64;
    let exp = (p - 1) / d;
    for g in 2..p {
        let cand = raw_pow(g, exp, p);
        if cand != 1 {
            // Check exact order d by testing proper prime divisors of d.
            let mut exact = true;
            let mut rem = d;
            let mut f = 2u64;
            while f * f <= rem {
                if rem % f == 0 {
                    if raw_pow(cand, d / f, p) == 1 {
                        exact = false;
                        break;
                    }
                    while rem % f == 0 {
                        rem /= f;
                    }
                }
                f += 1;
            }
            if exact && rem > 1 && raw_pow(cand, d / rem, p) == 1 {
                exact = false;
            }
            if exact {
                omega = cand;
                break;
            }
        }
    }
    if omega == 0 {
        return Err("failed to find primitive d-th root of unity".to_string());
    }
    let c_val = raw_pow(r, d, p);
    let mut xs = Vec::with_capacity(d as usize);
    let mut cur = r;
    for _ in 0..d {
        xs.push(cur);
        cur = curve.fp.mul(cur, omega, ops);
    }
    xs.sort_unstable();
    let mut points = Vec::new();
    for x in xs {
        let x2 = curve.fp.mul(x, x, ops);
        let rhs = curve.fp.add(
            curve.fp.add(curve.fp.mul(x2, x, ops), curve.fp.mul(curve.a, x, ops), ops),
            curve.b,
            ops,
        );
        if rhs == 0 {
            continue;
        }
        if let Some(y) = curve.fp.sqrt(rhs, ops) {
            points.push(Point::Affine {
                x,
                y: y.min(p - y),
            });
        }
    }
    let fb = FactorBase::new(curve, points)?;
    Ok((fb, c_val))
}

/// C1 Split-system Macaulay diagnostic over the FULL variable set `(x1, x2, x3, X)`
/// including the auxiliary variable `X` (`POLYNOMIAL_STRUCTURE.md` C1).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MacaulaySplitReport {
    pub degree: usize,
    pub num_monomials: usize,
    pub num_rows: usize,
    pub rank: usize,
    pub first_fall_detected: bool,
    pub pivot_ops: Ops,
}

fn dense_rank_mod_p(p: u64, mut rows: Vec<Vec<u64>>, ops: &mut Ops) -> (usize, bool) {
    if rows.is_empty() {
        return (0, false);
    }
    let cols = rows[0].len();
    let mut r = 0usize;
    let mut first_fall = false;
    for col in 0..cols {
        let Some(piv) = (r..rows.len()).find(|&i| rows[i][col] != 0) else {
            continue;
        };
        rows.swap(r, piv);
        ops.invs += 1;
        let inv = raw_pow(rows[r][col], p - 2, p);
        for j in col..cols {
            ops.muls += 1;
            rows[r][j] = raw_mul(rows[r][j], inv, p);
        }
        for i in (r + 1)..rows.len() {
            if rows[i][col] == 0 {
                continue;
            }
            let factor = rows[i][col];
            rows[i][col] = 0;
            let mut cleared_leading = true;
            for j in (col + 1)..cols {
                if rows[r][j] != 0 {
                    ops.muls += 1;
                    ops.adds += 1;
                    let prod = raw_mul(factor, rows[r][j], p);
                    rows[i][j] = if rows[i][j] >= prod {
                        rows[i][j] - prod
                    } else {
                        rows[i][j] + p - prod
                    };
                }
                if rows[i][j] != 0 && j < cols / 2 {
                    cleared_leading = false;
                }
            }
            if cleared_leading && rows[i].iter().any(|&v| v != 0) {
                first_fall = true;
            }
        }
        r += 1;
        if r == rows.len() {
            break;
        }
    }
    (r, first_fall)
}

/// Build the degree-`D` Macaulay matrix `M_D` mod `p` for the split summation
/// system `{S_3(x1, x2, X), S_3(X, x3, x_R)}` in the full 4-variable ring
/// `F_p[x1, x2, x3, X]` (graded reverse lex order, auxiliary `X` included).
pub fn macaulay_split_diagnostics(
    curve: Curve,
    x_r: u64,
    degree: usize,
) -> MacaulaySplitReport {
    let p = curve.fp.p;
    // Enumerate all 4-variable monomials (e0, e1, e2, e3) = (x1, x2, x3, X) of total degree <= D,
    // ordered descending by total degree then grevlex so leading columns correspond to highest degree.
    let mut monos: Vec<[u8; 4]> = Vec::new();
    for d in (0..=degree).rev() {
        for e0 in (0..=d).rev() {
            for e1 in (0..=(d - e0)).rev() {
                for e2 in (0..=(d - e0 - e1)).rev() {
                    let e3 = d - e0 - e1 - e2;
                    monos.push([e0 as u8, e1 as u8, e2 as u8, e3 as u8]);
                }
            }
        }
    }
    let mono_idx: std::collections::BTreeMap<[u8; 4], usize> = monos
        .iter()
        .enumerate()
        .map(|(i, &m)| (m, i))
        .collect();

    let norm = |v: i128| -> u64 { v.rem_euclid(p as i128) as u64 };
    let a = curve.a as i128;
    let b = curve.b as i128;
    let xr = x_r as i128;

    // Polynomial 1: S_3(x1, x2, X) (total degree 4).
    let poly1: Vec<([u8; 4], u64)> = vec![
        ([2, 0, 0, 2], norm(1)),
        ([1, 1, 0, 2], norm(-2)),
        ([0, 2, 0, 2], norm(1)),
        ([2, 1, 0, 1], norm(-2)),
        ([1, 2, 0, 1], norm(-2)),
        ([1, 0, 0, 1], norm(-2 * a)),
        ([0, 1, 0, 1], norm(-2 * a)),
        ([0, 0, 0, 1], norm(-4 * b)),
        ([2, 2, 0, 0], norm(1)),
        ([1, 1, 0, 0], norm(-2 * a)),
        ([1, 0, 0, 0], norm(-4 * b)),
        ([0, 1, 0, 0], norm(-4 * b)),
        ([0, 0, 0, 0], norm(a * a)),
    ]
    .into_iter()
    .filter(|&(_, c)| c != 0)
    .collect();

    // Polynomial 2: S_3(X, x3, x_R) specialized at x_R (total degree 4 in X, x3).
    let poly2: Vec<([u8; 4], u64)> = vec![
        ([0, 0, 2, 2], norm(1)),
        ([0, 0, 2, 1], norm(-2 * xr)),
        ([0, 0, 1, 2], norm(-2 * xr)),
        ([0, 0, 2, 0], norm(xr * xr)),
        ([0, 0, 0, 2], norm(xr * xr)),
        ([0, 0, 1, 1], norm(-2 * xr * xr - 2 * a)),
        ([0, 0, 1, 0], norm(-2 * a * xr - 4 * b)),
        ([0, 0, 0, 1], norm(-2 * a * xr - 4 * b)),
        ([0, 0, 0, 0], norm(a * a - 4 * b * xr)),
    ]
    .into_iter()
    .filter(|&(_, c)| c != 0)
    .collect();

    let mut rows = Vec::new();
    for poly in [&poly1, &poly2] {
        let pdeg = poly
            .iter()
            .map(|(e, _)| (e[0] + e[1] + e[2] + e[3]) as usize)
            .max()
            .unwrap_or(0);
        if pdeg > degree {
            continue;
        }
        let max_shift = degree - pdeg;
        for &m in &monos {
            let mdeg = (m[0] + m[1] + m[2] + m[3]) as usize;
            if mdeg > max_shift {
                continue;
            }
            let mut row = vec![0u64; monos.len()];
            for &(pe, coeff) in poly {
                let target_m = [m[0] + pe[0], m[1] + pe[1], m[2] + pe[2], m[3] + pe[3]];
                if let Some(&col) = mono_idx.get(&target_m) {
                    row[col] = (row[col] + coeff) % p;
                }
            }
            rows.push(row);
        }
    }

    let num_rows = rows.len();
    let mut pivot_ops = Ops::default();
    let (rank, first_fall_detected) = dense_rank_mod_p(p, rows, &mut pivot_ops);
    MacaulaySplitReport {
        degree,
        num_monomials: monos.len(),
        num_rows,
        rank,
        first_fall_detected,
        pivot_ops,
    }
}

// ===========================================================================
// Bootstrap 95% CI and Holm-Bonferroni statistical gate helpers
// ===========================================================================

/// Paired ratio bootstrap 95% CI summary (deterministic splitmix64 resamples).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BootstrapRatioCi {
    pub geom_mean_ratio: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub resamples: usize,
}

/// Compute paired log-ratio geometric mean and percentile bootstrap 95% CI.
pub fn bootstrap_paired_ratio_ci(
    ratios: &[f64],
    resamples: usize,
    seed: u64,
) -> Option<BootstrapRatioCi> {
    if ratios.is_empty() || ratios.iter().any(|&r| !r.is_finite() || r <= 0.0) || resamples < 100 {
        return None;
    }
    let logs: Vec<f64> = ratios.iter().map(|r| r.ln()).collect();
    let n = logs.len();
    let mean_log = logs.iter().sum::<f64>() / n as f64;
    let mut state = seed ^ 0x517c_c1b7_2722_0a95;
    let mut next_usize = |bound: usize| -> usize {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) as usize) % bound
    };
    let mut boot_means = Vec::with_capacity(resamples);
    for _ in 0..resamples {
        let mut sum = 0.0;
        for _ in 0..n {
            sum += logs[next_usize(n)];
        }
        boot_means.push((sum / n as f64).exp());
    }
    boot_means.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let lo_idx = ((resamples as f64) * 0.025).floor() as usize;
    let hi_idx = (((resamples as f64) * 0.975).ceil() as usize).min(resamples - 1);
    Some(BootstrapRatioCi {
        geom_mean_ratio: mean_log.exp(),
        ci_low: boot_means[lo_idx],
        ci_high: boot_means[hi_idx],
        resamples,
    })
}

/// Holm-Bonferroni step-down adjusted p-values (in original hypothesis order).
pub fn holm_bonferroni_adjust(p_values: &[f64]) -> Vec<f64> {
    let m = p_values.len();
    if m == 0 {
        return Vec::new();
    }
    let mut indexed: Vec<(usize, f64)> = p_values.iter().copied().enumerate().collect();
    indexed.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
    let mut adjusted = vec![0.0; m];
    let mut running_max = 0.0f64;
    for (rank, (orig_idx, p)) in indexed.into_iter().enumerate() {
        let mult = (m - rank) as f64;
        let adj = (p * mult).min(1.0);
        running_max = running_max.max(adj);
        adjusted[orig_idx] = running_max;
    }
    adjusted
}

#[cfg(test)]
mod multi_limb_and_structure_tests {
    use super::*;

    #[test]
    fn mont_fp_n_secp256k1_and_128bit_arithmetic_and_batch_inv() {
        // Test L = 4 (secp256k1: top bit of p is 1, exercises full carry path) and L = 2 (2^127 - 1).
        let fp256 = MontFpN::<4>::secp256k1();
        let mut ops = MultiOps::default();
        let zero = fp256.zero();
        let one = fp256.one();
        let p_minus_1 = fp256.neg(one, &mut ops);
        assert_eq!(fp256.add(p_minus_1, one, &mut ops), zero);
        assert_eq!(fp256.sub(zero, one, &mut ops), p_minus_1);
        // (-1) * (-1) == 1
        assert_eq!(fp256.mul(p_minus_1, p_minus_1, &mut ops), one);
        assert_eq!(fp256.square(p_minus_1, &mut ops), one);

        // Cross-check non-trivial 256-bit product & inversion: a * a^{-1} == 1.
        let a = fp256.to_mont([0x1234_5678_9abc_def1, 0xfedc_ba98_7654_3210, 42, 0x7fff_0001]);
        let b = fp256.to_mont([0x9999_8888_7777_6666, 0x1111_2222_3333_4444, 99, 0x1234_5678]);
        let a_inv = fp256.inv(a, &mut ops).unwrap();
        assert_eq!(fp256.mul(a, a_inv, &mut ops), one);
        let ab = fp256.mul(a, b, &mut ops);
        assert_eq!(fp256.mul(ab, a_inv, &mut ops), b);

        // Multi-block batch_inv for L = 4 (260 elements -> 2 blocks of 256).
        let inputs4: Vec<[u64; 4]> = (1..=260u64)
            .map(|k| fp256.from_u64(k * 997 + 13))
            .collect();
        let mut bops4 = MultiOps::default();
        let invs4 = fp256.batch_inv(&inputs4, &mut bops4).unwrap();
        assert_eq!(bops4.i, 2);
        assert_eq!(bops4.m, 260 * 3);
        for (&x, &ix) in inputs4.iter().zip(&invs4) {
            assert_eq!(fp256.mul(x, ix, &mut ops), one);
        }

        // L = 2 (2^127 - 1) batch_inv + NIST P-256 roundtrip.
        let fp127 = MontFpN::<2>::prime_127();
        let inputs2: Vec<[u64; 2]> = (1..=260u64)
            .map(|k| fp127.from_u64(k * 31337 + 7))
            .collect();
        let mut bops2 = MultiOps::default();
        let invs2 = fp127.batch_inv(&inputs2, &mut bops2).unwrap();
        assert_eq!(bops2.i, 2);
        for (&x, &ix) in inputs2.iter().zip(&invs2) {
            assert_eq!(fp127.mul(x, ix, &mut ops), fp127.one());
        }
        let p256 = MontFpN::<4>::nist_p256();
        let x_p256 = p256.from_u64(123456789);
        let ix_p256 = p256.inv(x_p256, &mut ops).unwrap();
        assert_eq!(p256.mul(x_p256, ix_p256, &mut ops), p256.one());
    }

    #[test]
    fn multi_limb_s3_and_quartic_match_table_one_counts() {
        let fp = MontFpN::<4>::secp256k1();
        let a = fp.zero();
        let b = fp.from_u64(7);
        let four_b = fp.from_u64(28);
        let a_sq = fp.zero();
        let x1 = fp.from_u64(11);
        let x2 = fp.from_u64(23);
        let xr = fp.from_u64(37);
        let x3 = fp.from_u64(41);

        let mut ops = MultiOps::default();
        let s3_a = s3_mont(fp, a, four_b, x1, x2, &mut ops);
        assert_eq!((ops.m, ops.s, ops.a), (3, 2, 8));

        let mut b_ops = MultiOps::default();
        let (b2, b1, b0) = b_polynomials_mont(fp, a, b, a_sq, xr, &mut b_ops);
        assert_eq!((b_ops.m, b_ops.s, b_ops.a), (2, 1, 11)); // no dummy a+0

        let mut q_ops = MultiOps::default();
        let quartic = horner_quartic_mont(fp, s3_a, b2, b1, b0, &mut q_ops);
        assert_eq!((q_ops.m, q_ops.s, q_ops.a), (28, 3, 22));

        let mut h_ops = MultiOps::default();
        let _ = horner_eval_quartic_mont(fp, &quartic, x3, &mut h_ops);
        assert_eq!((h_ops.m, h_ops.a, h_ops.e), (4, 4, 1));

        // Verify quartic evaluated at x3 matches resultant_mont(S3(x1,x2,.), S3(x3,xr,.)).
        let mut r_ops = MultiOps::default();
        let s3_b = s3_mont(fp, a, four_b, x3, xr, &mut r_ops);
        let res = resultant_mont(fp, s3_a, s3_b, &mut r_ops);
        let mut val = quartic[4];
        for i in (0..4).rev() {
            val = fp.add(fp.mul(val, x3, &mut r_ops), quartic[i], &mut r_ops);
        }
        assert_eq!(val, res);
    }

    #[test]
    fn polynomial_structure_c1_c2_c4_c5_checks() {
        let curve = Curve::new(97, 2, 3).unwrap();
        let base = FactorBase::new(
            curve,
            vec![
                Point::Affine { x: 0, y: 10 },
                Point::Affine { x: 1, y: 43 },
                Point::Affine { x: 3, y: 6 },
                Point::Affine { x: 4, y: 47 },
            ],
        )
        .unwrap();
        let target = Point::Affine { x: 4, y: 50 };

        // C2: Eliminant divides f and deg(E1) <= n.
        let c2 = eliminant_c2_eval(curve, &base, target).unwrap();
        assert!(c2.e1_divides_f);
        assert!(c2.deg_e1 <= base.len());
        assert!(c2.total_relations > 0);

        // C4: Pair-symmetric Gaudry invariants reproduce S_3 identically.
        let mut ops = Ops::default();
        for i in 0..base.len() {
            for j in i..base.len() {
                let xi = base.x(i);
                let xj = base.x(j);
                let u = curve.fp.add(xi, xj, &mut ops);
                let v = curve.fp.mul(xi, xj, &mut ops);
                assert_eq!(
                    s3_from_symmetric_invariants(curve, u, v, &mut ops),
                    s3_coefficients(curve, xi, xj, &mut ops)
                );
            }
        }

        // C5: Coset-sampled factor base x^d - c with d = 16 | 96.
        let (coset_fb, c_val) = coset_factor_base(curve, 16, 3, &mut ops).unwrap();
        assert!(!coset_fb.is_empty());
        for pt in &coset_fb.points {
            let Point::Affine { x, .. } = *pt else { unreachable!() };
            assert_eq!(raw_pow(x, 16, 97), c_val);
        }

        // C1: Split-system Macaulay matrix over full 4-variable ring (x1, x2, x3, X).
        let mac = macaulay_split_diagnostics(curve, 4, 5);
        assert_eq!(mac.num_monomials, 126); // C(5 + 4, 4) = 126
        assert_eq!(mac.num_rows, 10); // 2 polynomials * C(1 + 4, 4) = 10 rows at degree 5
        assert_eq!(mac.rank, 10);
    }

    #[test]
    fn bootstrap_ci_and_holm_bonferroni_behave_as_expected() {
        let ratios = [0.20, 0.22, 0.25, 0.21, 0.24, 0.23];
        let ci = bootstrap_paired_ratio_ci(&ratios, 2000, 12345).unwrap();
        assert!(ci.ci_low > 0.19 && ci.ci_high < 0.26);
        assert!(ci.geom_mean_ratio >= ci.ci_low && ci.geom_mean_ratio <= ci.ci_high);

        let adj = holm_bonferroni_adjust(&[0.01, 0.04, 0.03, 0.20]);
        assert!((adj[0] - 0.04).abs() < 1e-12);
        assert!((adj[2] - 0.09).abs() < 1e-12);
        assert!((adj[1] - 0.09).abs() < 1e-12); // monotonicity enforced
        assert!((adj[3] - 0.20).abs() < 1e-12);
    }

    #[test]
    fn four_way_interleaved_evaluators_match_scalar_on_l2_and_l4() {
        fn check_field<const L: usize>(fp: MontFpN<L>, a_u64: u64, b_u64: u64) {
            let mut setup = MultiOps::default();
            let a = fp.from_u64(a_u64);
            let b = fp.from_u64(b_u64);
            let four_b = fp.double(fp.double(b, &mut setup), &mut setup);
            let a_sq = fp.square(a, &mut setup);
            let s3_a = s3_mont(fp, a, four_b, fp.from_u64(11), fp.from_u64(23), &mut setup);
            let (b2, b1, b0) = b_polynomials_mont(fp, a, b, a_sq, fp.from_u64(37), &mut setup);
            let quartic = horner_quartic_mont(fp, s3_a, b2, b1, b0, &mut setup);

            let ts = [
                fp.from_u64(41),
                fp.from_u64(43),
                fp.from_u64(47),
                fp.from_u64(53),
            ];
            let mut ops_s = MultiOps::default();
            let mut expected_h = 0u8;
            for (lane, &t) in ts.iter().enumerate() {
                if horner_eval_quartic_mont(fp, &quartic, t, &mut ops_s) {
                    expected_h |= 1u8 << lane;
                }
            }
            let mut ops_4 = MultiOps::default();
            let actual_h = horner_eval_quartic_4way_mont(fp, &quartic, ts, &mut ops_4);
            assert_eq!(actual_h, expected_h);
            assert_eq!(ops_4, ops_s);

            // Plant matches in lanes 1 and 3 for both A2-proj and A2-aff.
            let v = fp.from_u64(7919);
            let rho = [fp.from_u64(101), fp.from_u64(211)];
            let u = [
                fp.mul(rho[0], v, &mut setup),
                fp.mul(rho[1], v, &mut setup),
            ];
            let taus = [
                [fp.from_u64(301), fp.from_u64(302)],
                [fp.from_u64(101), fp.from_u64(303)], // lane 1 hit on rho[0]
                [fp.from_u64(304), fp.from_u64(305)],
                [fp.from_u64(306), fp.from_u64(211)], // lane 3 hit on rho[1]
            ];

            let mut p_ops_s = MultiOps::default();
            let mut expected_p = 0u8;
            for (lane, &tau) in taus.iter().enumerate() {
                if a2_proj_triple_mont(fp, u, v, tau, &mut p_ops_s) {
                    expected_p |= 1u8 << lane;
                }
            }
            let mut p_ops_4 = MultiOps::default();
            let actual_p = a2_proj_4way_mont(fp, u, v, taus, &mut p_ops_4);
            assert_eq!(actual_p, 0b1010);
            assert_eq!(actual_p, expected_p);
            assert_eq!(p_ops_4, p_ops_s);

            let mut a_ops_s = MultiOps::default();
            let mut expected_a = 0u8;
            for (lane, &tau) in taus.iter().enumerate() {
                if a2_aff_triple_mont(fp, rho, tau, &mut a_ops_s) {
                    expected_a |= 1u8 << lane;
                }
            }
            let mut a_ops_4 = MultiOps::default();
            let actual_a = a2_aff_4way_mont(fp, rho, taus, &mut a_ops_4);
            assert_eq!(actual_a, 0b1010);
            assert_eq!(actual_a, expected_a);
            assert_eq!(a_ops_4, a_ops_s);
        }

        check_field(MontFpN::<2>::prime_127(), 1, 7);
        check_field(MontFpN::<4>::secp256k1(), 0, 7);
        check_field(MontFpN::<4>::nist_p256(), 1, 7);
    }
}
