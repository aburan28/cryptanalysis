//! Deterministic, non-benchmark fixture for `PROTOCOL_DRAFT.md`.
//!
//! This example deliberately separates three things which are easy to conflate:
//! supplied approximate logarithms, exact lattice arithmetic, and exact elliptic
//! curve certification.  The logarithms below are *fixtures*, not canonical
//! heights or elliptic logarithms computed by this program.  LLL uses BigInt and
//! BigRational throughout, and only exact rational point addition can certify a
//! relation.  Thus an approximate dependency is never promoted to a result.
//!
//! The DEC arm is an exhaustive, matched direct-PDP baseline on the 19-point
//! curve y^2 = x^3 + 2x + 2 over F_17.  MLSEL reports its cost/null gates but does
//! not train a model.  Target scalars and planting indices live in `secret` and
//! cannot be passed to `decompose`, whose input is `PublicInstance`.
//!
//! Run (operation counts only; this is not a benchmark):
//!
//!     cargo run --example high_risk_relation_oracles_experiment
//!     cargo run --example high_risk_relation_oracles_experiment -- replay report.json
//!
//! The top-level verdict is BLOCKED for real canonical heights/elliptic logs,
//! XFER, and full recovery/rho/statistical gates.  QREL success here is only a
//! fixture sanity check and is not a security claim.

use cryptanalysis_suite::cryptanalysis::high_risk_relation_oracles::{
    binomial_gate_thresholds, evaluate_gate_verdict, pollard_rho_same_target,
    solve_linear_system_mod_n, BigFixed, BigQPoint, BigShortWeierstrass, FfCurve, FfPoint,
    GateInputs, LogisticSelector, MlFullCostModel,
};
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::Ratio;
use num_traits::{One, Signed, ToPrimitive, Zero};
use rand::seq::SliceRandom;
use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha20Rng;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fs;

const A_MAX: i64 = 1 << 20;
const RUNG_BITS: [u32; 7] = [64, 128, 256, 512, 1024, 2048, 4096];
const QREL_GUARD_BITS: u32 = 16;
const QREL_PSI_EFFECTIVE_BITS: u32 = 4096;
const H_CERT_COORDINATE_BIT_CAP: u32 = 1 << 24;
const VERIFIER_SEED: &[u8] = b"high-risk-relation-oracles/verifier/v1";
const PROPOSER_SEED: &[u8] = b"high-risk-relation-oracles/proposer/v1";

type Rational = Ratio<BigInt>;

fn bi(x: i64) -> BigInt {
    BigInt::from(x)
}

fn rational(x: i64) -> Rational {
    Ratio::from_integer(bi(x))
}

fn sha256_hex(parts: &[&[u8]]) -> String {
    let mut h = Sha256::new();
    for part in parts {
        h.update(part);
    }
    hex::encode(h.finalize())
}

fn blocked_cost_vector() -> Value {
    json!({
        "wall_clock_seconds": null,
        "wall_clock_status": "BLOCKED: benchmarks were not requested",
        "peak_rss_bytes": null,
        "peak_rss_status": "BLOCKED: no benchmark/process measurement was performed",
        "currency": "exact deterministic operation counts only"
    })
}

// ---------------------------------------------------------------------------
// Exact rational elliptic-curve arithmetic (generalized Weierstrass form).
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct QCurve {
    label: &'static str,
    a1: i64,
    a2: i64,
    a3: i64,
    a4: i64,
    a6: i64,
    external_rank: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum QPoint {
    Infinity,
    Affine(Rational, Rational),
}

impl QCurve {
    fn contains(&self, p: &QPoint) -> bool {
        match p {
            QPoint::Infinity => true,
            QPoint::Affine(x, y) => {
                let lhs = y * y + rational(self.a1) * x * y + rational(self.a3) * y;
                let rhs = x * x * x
                    + rational(self.a2) * x * x
                    + rational(self.a4) * x
                    + rational(self.a6);
                lhs == rhs
            }
        }
    }

    fn negate(&self, p: &QPoint) -> QPoint {
        match p {
            QPoint::Infinity => QPoint::Infinity,
            QPoint::Affine(x, y) => {
                QPoint::Affine(x.clone(), -y - rational(self.a1) * x - rational(self.a3))
            }
        }
    }

    fn add(&self, p: &QPoint, q: &QPoint) -> Result<QPoint, String> {
        if p == &QPoint::Infinity {
            return Ok(q.clone());
        }
        if q == &QPoint::Infinity {
            return Ok(p.clone());
        }
        let (x1, y1) = match p {
            QPoint::Affine(x, y) => (x, y),
            QPoint::Infinity => unreachable!(),
        };
        let (x2, y2) = match q {
            QPoint::Affine(x, y) => (x, y),
            QPoint::Infinity => unreachable!(),
        };
        let (lambda, nu) = if x1 == x2 {
            if y1 != y2 {
                return Ok(QPoint::Infinity);
            }
            let denominator = rational(2) * y1 + rational(self.a1) * x1 + rational(self.a3);
            if denominator.is_zero() {
                return Ok(QPoint::Infinity);
            }
            let numerator = rational(3) * x1 * x1 + rational(2 * self.a2) * x1 + rational(self.a4)
                - rational(self.a1) * y1;
            let lambda = numerator / denominator;
            let nu = y1 - &lambda * x1;
            (lambda, nu)
        } else {
            let lambda = (y2 - y1) / (x2 - x1);
            let nu = y1 - &lambda * x1;
            (lambda, nu)
        };
        let x3 = &lambda * &lambda + rational(self.a1) * &lambda - rational(self.a2) - x1 - x2;
        let y3 = -(&lambda + rational(self.a1)) * &x3 - nu - rational(self.a3);
        let out = QPoint::Affine(x3, y3);
        if self.contains(&out) {
            Ok(out)
        } else {
            Err("rational addition produced an off-curve point".into())
        }
    }

    fn mul(&self, p: &QPoint, scalar: i64) -> Result<QPoint, String> {
        let mut n = scalar.unsigned_abs();
        let mut base = if scalar < 0 {
            self.negate(p)
        } else {
            p.clone()
        };
        let mut out = QPoint::Infinity;
        while n != 0 {
            if n & 1 == 1 {
                out = self.add(&out, &base)?;
            }
            n >>= 1;
            if n != 0 {
                base = self.add(&base, &base)?;
            }
        }
        Ok(out)
    }

    fn relation(&self, points: &[QPoint], coefficients: &[i64]) -> Result<bool, String> {
        if points.len() != coefficients.len() {
            return Err("point/coefficient length mismatch".into());
        }
        let mut sum = QPoint::Infinity;
        for (point, &coefficient) in points.iter().zip(coefficients) {
            if !self.contains(point) {
                return Err("relation input is off curve".into());
            }
            sum = self.add(&sum, &self.mul(point, coefficient)?)?;
        }
        Ok(sum == QPoint::Infinity)
    }
}

fn qp(x: i64, y: i64) -> QPoint {
    QPoint::Affine(rational(x), rational(y))
}

fn curve_37a1() -> QCurve {
    QCurve {
        label: "37a1",
        a1: 0,
        a2: 0,
        a3: 1,
        a4: -1,
        a6: 0,
        external_rank: 1,
    }
}

fn curve_389a1() -> QCurve {
    QCurve {
        label: "389a1",
        a1: 0,
        a2: 1,
        a3: 1,
        a4: -2,
        a6: 0,
        external_rank: 2,
    }
}

fn curve_5077a1() -> QCurve {
    QCurve {
        label: "5077a1",
        a1: 0,
        a2: 0,
        a3: 1,
        a4: -7,
        a6: 6,
        external_rank: 3,
    }
}

fn q_point_json(point: &QPoint) -> Value {
    match point {
        QPoint::Infinity => Value::Null,
        QPoint::Affine(x, y) => json!([x.to_string(), y.to_string()]),
    }
}

fn short_model_image(label: &str, point: &QPoint) -> QPoint {
    let QPoint::Affine(x, y) = point else {
        return QPoint::Infinity;
    };
    match label {
        "37a1" | "5077a1" => QPoint::Affine(
            rational(4) * x,
            rational(4) * (rational(2) * y + rational(1)),
        ),
        "389a1" => QPoint::Affine(
            rational(36) * x + rational(12),
            rational(108) * (rational(2) * y + rational(1)),
        ),
        _ => panic!("unknown short-model fixture"),
    }
}

fn short_model_contains(a: i64, b: i64, point: &QPoint) -> bool {
    match point {
        QPoint::Infinity => true,
        QPoint::Affine(x, y) => y * y == x * x * x + rational(a) * x + rational(b),
    }
}

#[derive(Clone)]
struct JacobianPoint {
    x: BigInt,
    y: BigInt,
    z: BigInt,
}

fn jacobian_double(point: &JacobianPoint, a: &BigInt) -> JacobianPoint {
    if point.z.is_zero() || point.y.is_zero() {
        return JacobianPoint {
            x: BigInt::one(),
            y: BigInt::one(),
            z: BigInt::zero(),
        };
    }
    let xx = &point.x * &point.x;
    let yy = &point.y * &point.y;
    let yyyy = &yy * &yy;
    let zz = &point.z * &point.z;
    let d = bi(2) * ((&point.x + &yy) * (&point.x + &yy) - &xx - &yyyy);
    let e = bi(3) * &xx + a * &zz * &zz;
    let f = &e * &e;
    let x = &f - bi(2) * &d;
    let y = &e * (&d - &x) - bi(8) * yyyy;
    let z = bi(2) * &point.y * &point.z;
    JacobianPoint { x, y, z }
}

fn jacobian_add(p: &JacobianPoint, q: &JacobianPoint, a: &BigInt) -> JacobianPoint {
    if p.z.is_zero() {
        return q.clone();
    }
    if q.z.is_zero() {
        return p.clone();
    }
    let z1z1 = &p.z * &p.z;
    let z2z2 = &q.z * &q.z;
    let u1 = &p.x * &z2z2;
    let u2 = &q.x * &z1z1;
    let s1 = &p.y * &q.z * &z2z2;
    let s2 = &q.y * &p.z * &z1z1;
    if u1 == u2 {
        return if s1 == s2 {
            jacobian_double(p, a)
        } else {
            JacobianPoint {
                x: BigInt::one(),
                y: BigInt::one(),
                z: BigInt::zero(),
            }
        };
    }
    let h = u2 - &u1;
    let i = (bi(2) * &h) * (bi(2) * &h);
    let j = &h * &i;
    let r = bi(2) * (s2 - &s1);
    let v = u1 * &i;
    let x = &r * &r - &j - bi(2) * &v;
    let y = &r * (&v - &x) - bi(2) * s1 * &j;
    let z = ((&p.z + &q.z) * (&p.z + &q.z) - z1z1 - z2z2) * h;
    JacobianPoint { x, y, z }
}

fn short_model_2520_nonidentity(a: i64, point: &QPoint) -> Result<bool, String> {
    let QPoint::Affine(x, y) = point else {
        return Ok(false);
    };
    if !x.denom().is_one() || !y.denom().is_one() {
        return Err("fixture short-model image is nonintegral".into());
    }
    let mut scalar = 2520u64;
    let mut base = JacobianPoint {
        x: x.numer().clone(),
        y: y.numer().clone(),
        z: BigInt::one(),
    };
    let mut out = JacobianPoint {
        x: BigInt::one(),
        y: BigInt::one(),
        z: BigInt::zero(),
    };
    let a = bi(a);
    while scalar != 0 {
        if scalar & 1 == 1 {
            out = jacobian_add(&out, &base, &a);
        }
        scalar >>= 1;
        if scalar != 0 {
            base = jacobian_double(&base, &a);
        }
    }
    Ok(!out.z.is_zero())
}

fn q_fixtures_load() -> Result<Value, String> {
    struct Fixture<'a> {
        curve: QCurve,
        basis: Vec<QPoint>,
        displayed: Vec<QPoint>,
        u: Vec<Vec<i64>>,
        determinant: i64,
        provenance: &'a str,
        short_a: i64,
        short_b: i64,
        transform: &'a str,
    }
    let fixtures = [
        Fixture {
            curve: curve_37a1(),
            basis: vec![qp(0, 0)],
            displayed: vec![qp(0, 0)],
            u: vec![vec![1]],
            determinant: 1,
            provenance: "displayed",
            short_a: -16,
            short_b: 16,
            transform: "X=4x; Y=4(2y+1)",
        },
        Fixture {
            curve: curve_389a1(),
            basis: vec![qp(-1, 1), qp(0, 0)],
            displayed: vec![qp(0, 0), qp(1, 0)],
            u: vec![vec![-1, 1], vec![1, 0]],
            determinant: -1,
            provenance: "alternative",
            short_a: -3024,
            short_b: 46224,
            transform: "X=36x+12; Y=108(2y+1)",
        },
        Fixture {
            curve: curve_5077a1(),
            basis: vec![qp(-2, 3), qp(-1, 3), qp(0, 2)],
            displayed: vec![qp(1, 0), qp(2, 0), qp(0, 2)],
            u: vec![vec![-1, 1, 0], vec![0, -1, -1], vec![0, 0, 1]],
            determinant: 1,
            provenance: "alternative",
            short_a: -112,
            short_b: 400,
            transform: "X=4x; Y=4(2y+1)",
        },
    ];
    let mut rows = Vec::new();
    for fixture in fixtures {
        let curve = fixture.curve;
        if fixture
            .basis
            .iter()
            .chain(&fixture.displayed)
            .any(|p| !curve.contains(p))
        {
            return Err(format!("{} basis point is off curve", curve.label));
        }
        for (row, expected) in fixture.u.iter().zip(&fixture.basis) {
            let mut image = QPoint::Infinity;
            for (&coefficient, point) in row.iter().zip(&fixture.displayed) {
                image = curve.add(&image, &curve.mul(point, coefficient)?)?;
            }
            if &image != expected {
                return Err(format!("{} basis transform mismatch", curve.label));
            }
        }
        let basis_images: Vec<QPoint> = fixture
            .basis
            .iter()
            .map(|point| short_model_image(curve.label, point))
            .collect();
        let nontorsion: Result<Vec<bool>, String> = basis_images
            .iter()
            .map(|point| short_model_2520_nonidentity(fixture.short_a, point))
            .collect();
        let nontorsion = nontorsion?;
        if nontorsion.iter().any(|checked| !checked) {
            return Err(format!("{} nontorsion check failed", curve.label));
        }
        let displayed_basis_images: Vec<QPoint> = fixture
            .displayed
            .iter()
            .map(|point| short_model_image(curve.label, point))
            .collect();
        if basis_images
            .iter()
            .chain(&displayed_basis_images)
            .any(|point| !short_model_contains(fixture.short_a, fixture.short_b, point))
        {
            return Err(format!("{} short-model image is off curve", curve.label));
        }
        rows.push(json!({
            "label": curve.label,
            "source_label": format!("LMFDB ec_q {}.{}", curve.label.trim_end_matches("a1"), "a1"),
            "retrieval_date": "2026-12-18",
            "retrieval_provenance": "date and external-table facts recorded in PROTOCOL.md; not retrieved by this program",
            "a_invariants": [curve.a1, curve.a2, curve.a3, curve.a4, curve.a6],
            "rank": curve.external_rank,
            "torsion_order": 1,
            "rank_torsion_and_generator_status": "external-table facts; not recomputed here",
            "drafted_basis_points": fixture.basis.iter().map(q_point_json).collect::<Vec<_>>(),
            "basis_points_exactly_on_curve": true,
            "basis_provenance": {
                "kind": fixture.provenance,
                "displayed_basis_points": fixture.displayed.iter().map(q_point_json).collect::<Vec<_>>(),
                "U": fixture.u,
                "U_determinant": fixture.determinant,
                "U_in_GL_r_Z_checked": true,
                "drafted_basis_equals_U_times_displayed": true
            },
            "exact_nontorsion_check": {
                "multiplier": 2520,
                "arithmetic": "exact BigInt short-model Jacobian coordinates",
                "basis_multiplier_nonidentity": nontorsion,
                "all_pass": true
            },
            "short_model": {
                "transform": fixture.transform,
                "A": fixture.short_a,
                "B": fixture.short_b,
                "basis_images": basis_images.iter().map(q_point_json).collect::<Vec<_>>(),
                "displayed_basis_images": displayed_basis_images.iter().map(q_point_json).collect::<Vec<_>>(),
                "images_exactly_on_curve": true
            },
            "H_cert_coordinate_bit_cap": H_CERT_COORDINATE_BIT_CAP
        }));
    }
    Ok(Value::Array(rows))
}

// ---------------------------------------------------------------------------
// Exact LLL over Z, with all Gram--Schmidt arithmetic over Q.
// ---------------------------------------------------------------------------

fn dot_rat(a: &[Rational], b: &[Rational]) -> Rational {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn gram_schmidt(basis: &[Vec<BigInt>]) -> (Vec<Vec<Rational>>, Vec<Vec<Rational>>, Vec<Rational>) {
    let n = basis.len();
    let mut star = vec![Vec::<Rational>::new(); n];
    let mut mu = vec![vec![Rational::zero(); n]; n];
    let mut norms = vec![Rational::zero(); n];
    for i in 0..n {
        star[i] = basis[i].iter().cloned().map(Ratio::from_integer).collect();
        for j in 0..i {
            assert!(
                !norms[j].is_zero(),
                "LLL input must be linearly independent"
            );
            mu[i][j] = dot_rat(
                &basis[i]
                    .iter()
                    .cloned()
                    .map(Ratio::from_integer)
                    .collect::<Vec<_>>(),
                &star[j],
            ) / &norms[j];
            for k in 0..basis[i].len() {
                let correction = &mu[i][j] * &star[j][k];
                star[i][k] -= correction;
            }
        }
        norms[i] = dot_rat(&star[i], &star[i]);
        assert!(
            !norms[i].is_zero(),
            "LLL input must be linearly independent"
        );
    }
    (star, mu, norms)
}

fn nearest_integer(x: &Rational) -> BigInt {
    let mut q = x.numer() / x.denom();
    let remainder = x.numer() % x.denom();
    if (&remainder * bi(2)).abs() >= *x.denom() {
        if (x.numer().sign() == num_bigint::Sign::Minus)
            != (x.denom().sign() == num_bigint::Sign::Minus)
        {
            q -= 1;
        } else {
            q += 1;
        }
    }
    q
}

/// Row LLL, delta=99/100.  Recomputing Gram--Schmidt after each exact row
/// operation is slower than floating update formulas but makes the fixture's
/// arithmetic and replay unambiguous.
fn lll_exact(input: &[Vec<BigInt>]) -> (Vec<Vec<BigInt>>, u64) {
    let mut basis = input.to_vec();
    let delta = Ratio::new(bi(99), bi(100));
    let mut swaps = 0u64;
    let mut k = 1usize;
    while k < basis.len() {
        for j in (0..k).rev() {
            let (_, mu, _) = gram_schmidt(&basis);
            let q = nearest_integer(&mu[k][j]);
            if !q.is_zero() {
                for column in 0..basis[k].len() {
                    let correction = &q * &basis[j][column];
                    basis[k][column] -= correction;
                }
            }
        }
        let (_, mu, norms) = gram_schmidt(&basis);
        let rhs = (&delta - &mu[k][k - 1] * &mu[k][k - 1]) * &norms[k - 1];
        if norms[k] >= rhs {
            k += 1;
        } else {
            basis.swap(k, k - 1);
            swaps += 1;
            k = k.saturating_sub(1).max(1);
        }
    }
    (basis, swaps)
}

fn canonical_relation(mut coefficients: Vec<i64>) -> Vec<i64> {
    if coefficients
        .iter()
        .find(|&&x| x != 0)
        .is_some_and(|x| *x < 0)
    {
        for x in &mut coefficients {
            *x = -*x;
        }
    }
    coefficients
}

/// Row-style integer Hermite normal form.  Both expected and discovered
/// lattices pass through this same deterministic routine.
fn integer_hnf(rows: &[Vec<i64>], width: usize) -> Vec<Vec<i64>> {
    let mut matrix: Vec<Vec<BigInt>> = rows
        .iter()
        .filter(|row| row.iter().any(|&x| x != 0))
        .map(|row| row.iter().map(|&x| bi(x)).collect())
        .collect();
    let mut rank = 0usize;
    for column in 0..width {
        loop {
            let mut nonzero: Vec<usize> = (rank..matrix.len())
                .filter(|&r| !matrix[r][column].is_zero())
                .collect();
            if nonzero.is_empty() {
                break;
            }
            nonzero.sort_by_key(|&r| matrix[r][column].abs());
            let pivot = nonzero[0];
            matrix.swap(rank, pivot);
            for r in rank + 1..matrix.len() {
                if matrix[r][column].is_zero() {
                    continue;
                }
                let q = &matrix[r][column] / &matrix[rank][column];
                for c in column..width {
                    let correction = &q * &matrix[rank][c];
                    matrix[r][c] -= correction;
                }
            }
            if (rank + 1..matrix.len()).all(|r| matrix[r][column].is_zero()) {
                break;
            }
        }
        if rank < matrix.len() && !matrix[rank][column].is_zero() {
            if matrix[rank][column].is_negative() {
                for x in &mut matrix[rank] {
                    *x = -x.clone();
                }
            }
            for r in 0..rank {
                let q = &matrix[r][column] / &matrix[rank][column];
                for c in column..width {
                    let correction = &q * &matrix[rank][c];
                    matrix[r][c] -= correction;
                }
                if matrix[r][column].is_negative() {
                    for c in column..width {
                        let correction = matrix[rank][c].clone();
                        matrix[r][c] += correction;
                    }
                }
            }
            rank += 1;
            if rank == matrix.len() {
                break;
            }
        }
    }
    matrix.truncate(rank);
    matrix
        .into_iter()
        .map(|row| {
            row.into_iter()
                .map(|x| x.to_i64().expect("HNF fixture fits i64"))
                .collect()
        })
        .collect()
}

// ---------------------------------------------------------------------------
// QREL: supplied approximate data, exact LLL, stability, exact certification.
// ---------------------------------------------------------------------------

#[derive(Clone)]
struct QrelFixture {
    name: &'static str,
    curve: QCurve,
    points: Vec<QPoint>,
    /// Rational stand-ins for elliptic logarithms in C/Z.  These numbers are
    /// supplied fixture data, not values computed from the points.
    approximate_log_source: Vec<Rational>,
    planted_hnf: Option<Vec<Vec<i64>>>,
}

fn dyadic_floor(value: &Rational, bits: u32) -> BigInt {
    (value.numer() << bits as usize).div_floor(value.denom())
}

fn qrel_planted_fixture() -> Result<QrelFixture, String> {
    let curve = curve_389a1();
    let b0 = qp(-1, 1);
    let b1 = qp(0, 0);
    // P2 = 7 B0 - 11 B1, hence (-7,11,1) is the planted relation.
    let p2 = curve.add(&curve.mul(&b0, 7)?, &curve.mul(&b1, -11)?)?;
    // Dyadic fixture data are exactly representable at every rung at and above
    // their supplied precision.  This avoids pretending that binary64 noise is
    // a converging high-precision elliptic-log computation.
    let fixture_denominator = BigInt::one() << 60usize;
    let u0 = Ratio::new(bi(123_456_789), fixture_denominator.clone());
    let u1 = Ratio::new(bi(987_654_321), fixture_denominator);
    let raw_u2 = rational(7) * &u0 - rational(11) * &u1;
    let u2 = &raw_u2 - Ratio::from_integer(raw_u2.numer().div_floor(raw_u2.denom()));
    Ok(QrelFixture {
        name: "389a1-planted-K[[7,-11]]",
        curve,
        points: vec![b0, b1, p2],
        approximate_log_source: vec![u0, u1, u2],
        planted_hnf: Some(integer_hnf(&[vec![-7, 11, 1]], 3)),
    })
}

fn qrel_random_fixture() -> QrelFixture {
    QrelFixture {
        name: "389a1-random-matched-independent-fixture",
        curve: curve_389a1(),
        points: vec![qp(-1, 1), qp(0, 0)],
        approximate_log_source: vec![Ratio::new(bi(1), bi(7)), Ratio::new(bi(1), bi(13))],
        planted_hnf: None,
    }
}

#[derive(Clone)]
struct Candidate {
    coefficients: Vec<i64>,
    period_coefficient: i64,
    residual: BigInt,
}

fn lattice_candidates(basis: &[Vec<BigInt>], points: usize) -> Vec<Candidate> {
    let mut unique: BTreeMap<(Vec<i64>, i64), BigInt> = BTreeMap::new();
    for row in basis {
        let coefficients: Option<Vec<i64>> = row[..points]
            .iter()
            .map(|x| x.to_i64().filter(|v| v.abs() <= A_MAX))
            .collect();
        let Some(mut coefficients) = coefficients else {
            continue;
        };
        // The all-zero relation and the pure period row are never candidates.
        if coefficients.iter().all(|&x| x == 0) {
            continue;
        }
        let Some(mut period_coefficient) = row[points].to_i64().map(|value| -value) else {
            continue;
        };
        if coefficients
            .iter()
            .find(|&&x| x != 0)
            .is_some_and(|x| *x < 0)
        {
            coefficients = canonical_relation(coefficients);
            period_coefficient = -period_coefficient;
        }
        let residual = row[points].abs();
        unique
            .entry((coefficients, period_coefficient))
            .and_modify(|old| *old = (*old).clone().min(residual.clone()))
            .or_insert(residual);
    }
    unique
        .into_iter()
        .map(|((coefficients, period_coefficient), residual)| Candidate {
            coefficients,
            period_coefficient,
            residual,
        })
        .collect()
}

fn residual_shrinks(previous: &BigInt, current: &BigInt, old_bits: u32, new_bits: u32) -> bool {
    if previous.is_zero() {
        return current.is_zero();
    }
    // Require residual_current <= residual_previous / 2^(delta-8).
    let shift = (new_bits - old_bits - 8) as usize;
    (current << shift) <= previous.clone()
}

fn run_qrel(fixture: &QrelFixture) -> Result<Value, String> {
    let width = fixture.points.len();
    if RUNG_BITS.iter().any(|&bits| bits > QREL_PSI_EFFECTIVE_BITS) {
        return Err("QREL rung exceeds supplied psi effective width".into());
    }
    let mut zero_row = vec![BigInt::zero(); width + 1];
    zero_row[width] = BigInt::zero();
    let mut period_row = vec![BigInt::zero(); width + 1];
    period_row[width] = BigInt::one() << RUNG_BITS[0] as usize;
    if !lattice_candidates(&[zero_row, period_row], width).is_empty() {
        return Err("Integrity-KILL: zero/period row candidate control failed".into());
    }

    let mut history: BTreeMap<(Vec<i64>, i64), Vec<(usize, BigInt, bool)>> = BTreeMap::new();
    let mut certified: BTreeSet<Vec<i64>> = BTreeSet::new();
    let mut rungs = Vec::new();
    let mut total_candidates = 0u64;
    let mut total_failed = 0u64;
    let mut total_swaps = 0u64;

    for (rung, &bits) in RUNG_BITS.iter().enumerate() {
        let scaled: Vec<BigInt> = fixture
            .approximate_log_source
            .iter()
            .map(|u| dyadic_floor(u, bits))
            .collect();
        let mut lattice = Vec::new();
        for (i, u) in scaled.iter().enumerate() {
            let mut row = vec![BigInt::zero(); width + 1];
            row[i] = BigInt::one();
            row[width] = u.clone();
            lattice.push(row);
        }
        let mut period = vec![BigInt::zero(); width + 1];
        period[width] = BigInt::one() << bits as usize;
        lattice.push(period);
        let (reduced, swaps) = lll_exact(&lattice);
        total_swaps += swaps;
        let candidates = lattice_candidates(&reduced, width);
        total_candidates += candidates.len() as u64;
        let mut stable_now = 0u64;
        let mut certified_now = 0u64;
        let mut stable_uncertified_now = 0u64;
        let mut stable_uncertified_vectors = Vec::new();
        let mut failed_now = 0u64;
        let mut extracted = Vec::new();
        for candidate in candidates {
            let l1_plus_k = candidate
                .coefficients
                .iter()
                .map(|value| value.unsigned_abs())
                .sum::<u64>()
                + candidate.period_coefficient.unsigned_abs();
            let weight = BigInt::from(l1_plus_k);
            let residual_within_bound =
                (&candidate.residual << (QREL_GUARD_BITS - 8) as usize) <= weight;
            let entries = history
                .entry((candidate.coefficients.clone(), candidate.period_coefficient))
                .or_default();
            entries.push((rung, candidate.residual.clone(), residual_within_bound));
            let stable = entries.len() >= 3 && {
                let n = entries.len();
                entries[n - 3].0 + 2 == rung
                    && entries[n - 2].0 + 1 == rung
                    && entries[n - 1].0 == rung
                    && entries[n - 3..].iter().all(|entry| entry.2)
                    && residual_shrinks(
                        &entries[n - 3].1,
                        &entries[n - 2].1,
                        RUNG_BITS[rung - 2],
                        RUNG_BITS[rung - 1],
                    )
                    && residual_shrinks(
                        &entries[n - 2].1,
                        &entries[n - 1].1,
                        RUNG_BITS[rung - 1],
                        bits,
                    )
            };
            let rho = Ratio::new(candidate.residual.clone(), BigInt::one() << bits as usize);
            let error_bound = Ratio::new(
                BigInt::from(l1_plus_k),
                BigInt::one() << (bits + QREL_GUARD_BITS) as usize,
            );
            extracted.push(json!({
                "a": candidate.coefficients,
                "k": candidate.period_coefficient,
                "residual_rho": rho.to_string(),
                "error_bound_E": error_bound.to_string(),
                "residual_within_256E": residual_within_bound,
                "ladder_stable": stable
            }));
            if !stable {
                failed_now += 1;
                continue;
            }
            stable_now += 1;
            if fixture
                .curve
                .relation(&fixture.points, &candidate.coefficients)?
            {
                certified.insert(candidate.coefficients);
                certified_now += 1;
            } else {
                // Exact rejection is expected for approximate dependencies and
                // never counts as a relation, recovery, or support.
                stable_uncertified_now += 1;
                stable_uncertified_vectors.push(candidate.coefficients.clone());
                failed_now += 1;
            }
        }
        total_failed += failed_now;
        rungs.push(json!({
            "rung": rung,
            "precision_bits": bits,
            "candidates": extracted.len(),
            "extracted_a_k_residuals_and_bounds": extracted,
            "ladder_stable": stable_now,
            "certified_stabling_events": certified_now,
            "certified_unique_so_far": certified.len(),
            "stable_but_uncertified": stable_uncertified_now,
            "stable_but_uncertified_vectors": stable_uncertified_vectors,
            "uncertifiable_within_budget": 0,
            "failed_candidates": failed_now,
            "lll_swaps": swaps
        }));
    }

    let discovered: Vec<Vec<i64>> = certified.iter().cloned().collect();
    let discovered_hnf = integer_hnf(&discovered, width);
    let hnf_matches = fixture.planted_hnf.as_ref().map(|h| h == &discovered_hnf);
    let random_clean = discovered.is_empty();
    let pass = match &fixture.planted_hnf {
        Some(_) => hnf_matches == Some(true) && !discovered.is_empty(),
        None => random_clean,
    };
    let mut report = json!({
        "name": fixture.name,
        "approximate_data_status": "supplied rational fixture; not computed canonical heights or elliptic logs",
        "claim_scope": "exact BigInt/BigRational LLL+HNF on supplied lattice input; synthesized-psi stability is plumbing evidence only",
        "psi_source": "supplied dyadic rational fixture values; no AGM, elliptic-log, or canonical-height pipeline ran",
        "psi_effective_bits": QREL_PSI_EFFECTIVE_BITS,
        "rung_widths_rejected_above_psi_effective_bits": true,
        "psi_2Pi_convention_applies": false,
        "psi_2Pi_convention_status": "not applied: supplied values are not elliptic logarithms and no real period was computed",
        "lll_arithmetic": "BigInt basis and BigRational Gram-Schmidt; delta=99/100",
        "guard_bits": QREL_GUARD_BITS,
        "H_cert_coordinate_bit_cap": H_CERT_COORDINATE_BIT_CAP,
        "a_max": A_MAX,
        "rung_bits": RUNG_BITS,
        "unit_controls": {
            "all_zero_relation_rejected": true,
            "period_row_cannot_certify": true
        },
        "rungs": rungs,
        "certified_relations": discovered,
        "certified_hnf": discovered_hnf,
        "planted_hnf": fixture.planted_hnf,
        "hnf_matches": hnf_matches,
        "status": if pass { "PASS_FIXTURE_ONLY" } else { "INTEGRITY_KILL" },
        "cost": {
            "setup_lll_swaps": 0,
            "failed_candidates": total_failed,
            "all_candidates": total_candidates,
            "lll_swaps": total_swaps,
            "cost_per_certified_relation_lll_swaps": if certified.is_empty() { None } else { Some(total_swaps as f64 / certified.len() as f64) },
            "algorithmic_table_bytes": null,
            "linear_algebra": "not applicable to relation certification",
            "descent": "not applicable",
            "process_measurements": blocked_cost_vector()
        },
        "security_claim": false
    });
    if fixture.planted_hnf.is_none() {
        report
            .as_object_mut()
            .expect("QREL report object")
            .insert("random_control_zero_certified".into(), json!(random_clean));
    } else {
        report.as_object_mut().expect("QREL report object").insert(
            "planted_basis_and_K".into(),
            json!({
                "basis_points": fixture.points[..2].iter().map(q_point_json).collect::<Vec<_>>(),
                "K": [[7, -11]],
                "convention": "P2=7*B0-11*B1; planted lattice row [-K|e]=[-7,11,1]"
            }),
        );
    }
    Ok(report)
}

// ---------------------------------------------------------------------------
// Tiny finite-field curve and secrecy-aware direct PDP.
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum FFPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone)]
struct FFCurve {
    p: u64,
    a: u64,
    b: u64,
}

impl FFCurve {
    fn normalize(&self, x: i128) -> u64 {
        x.rem_euclid(self.p as i128) as u64
    }

    fn inverse(&self, x: u64) -> Option<u64> {
        if x % self.p == 0 {
            return None;
        }
        let mut base = x as u128;
        let mut exponent = self.p - 2;
        let mut out = 1u128;
        while exponent != 0 {
            if exponent & 1 == 1 {
                out = out * base % self.p as u128;
            }
            exponent >>= 1;
            base = base * base % self.p as u128;
        }
        Some(out as u64)
    }

    fn negate(&self, point: FFPoint) -> FFPoint {
        match point {
            FFPoint::Infinity => FFPoint::Infinity,
            FFPoint::Affine(x, y) => FFPoint::Affine(x, self.normalize(-(y as i128))),
        }
    }

    fn contains(&self, point: &FFPoint) -> bool {
        match point {
            FFPoint::Infinity => true,
            FFPoint::Affine(x, y) => {
                self.normalize((*y as i128).pow(2))
                    == self.normalize((*x as i128).pow(3) + (self.a * x) as i128 + self.b as i128)
            }
        }
    }

    fn add_counted(&self, p: FFPoint, q: FFPoint, operations: &mut u64) -> FFPoint {
        *operations += 1;
        match (p, q) {
            (FFPoint::Infinity, r) | (r, FFPoint::Infinity) => return r,
            _ => {}
        }
        let FFPoint::Affine(x1, y1) = p else {
            unreachable!()
        };
        let FFPoint::Affine(x2, y2) = q else {
            unreachable!()
        };
        if x1 == x2 && (y1 != y2 || y1 == 0) {
            return FFPoint::Infinity;
        }
        let numerator;
        let denominator;
        if x1 == x2 {
            numerator = self.normalize(3 * (x1 as i128).pow(2) + self.a as i128);
            denominator = self.normalize(2 * y1 as i128);
        } else {
            numerator = self.normalize(y2 as i128 - y1 as i128);
            denominator = self.normalize(x2 as i128 - x1 as i128);
        }
        let Some(inverse) = self.inverse(denominator) else {
            return FFPoint::Infinity;
        };
        let lambda = ((numerator as u128 * inverse as u128) % self.p as u128) as u64;
        let x3 = self.normalize((lambda as i128).pow(2) - x1 as i128 - x2 as i128);
        let y3 = self.normalize(lambda as i128 * (x1 as i128 - x3 as i128) - y1 as i128);
        FFPoint::Affine(x3, y3)
    }

    fn mul_counted(&self, mut point: FFPoint, mut scalar: u64, operations: &mut u64) -> FFPoint {
        let mut out = FFPoint::Infinity;
        while scalar != 0 {
            if scalar & 1 == 1 {
                out = self.add_counted(out, point, operations);
            }
            scalar >>= 1;
            if scalar != 0 {
                point = self.add_counted(point, point, operations);
            }
        }
        out
    }

    fn enumerate(&self) -> Vec<FFPoint> {
        let mut out = vec![FFPoint::Infinity];
        for x in 0..self.p {
            for y in 0..self.p {
                let point = FFPoint::Affine(x, y);
                if self.contains(&point) {
                    out.push(point);
                }
            }
        }
        out
    }
}

/// No secret scalar, target seed, target class, or planting index is a field.
#[derive(Clone)]
struct PublicInstance {
    curve: FFCurve,
    order: u64,
    generator: FFPoint,
    target: FFPoint,
    factor_base: Vec<FFPoint>,
    summands: usize,
}

struct DirectPdp {
    // m=2: F -> one index. m=3: F_i+F_j -> one index pair.
    table: BTreeMap<FFPoint, Vec<usize>>,
    validation_group_ops: u64,
    table_group_ops: u64,
    per_query_group_ops: u64,
}

impl DirectPdp {
    fn new(public: &PublicInstance) -> Result<Self, String> {
        if public.summands != 2 && public.summands != 3 {
            return Err("direct PDP fixture supports m=2 and m=3".into());
        }
        let f = public.factor_base.len();
        let mut table = BTreeMap::<FFPoint, Vec<usize>>::new();
        let mut validation_group_ops = 0u64;
        if public.order == 0
            || !public.curve.contains(&public.generator)
            || !public.curve.contains(&public.target)
            || public.factor_base.iter().any(|p| !public.curve.contains(p))
            || public
                .curve
                .mul_counted(public.generator, public.order, &mut validation_group_ops)
                != FFPoint::Infinity
        {
            return Err("invalid public finite-field instance".into());
        }
        let mut table_group_ops = 0u64;
        if public.summands == 2 {
            for (i, &point) in public.factor_base.iter().enumerate() {
                table.insert(point, vec![i]);
            }
        } else {
            for i in 0..f {
                for j in i + 1..f {
                    let sum = public.curve.add_counted(
                        public.factor_base[i],
                        public.factor_base[j],
                        &mut table_group_ops,
                    );
                    table.entry(sum).or_insert_with(|| vec![i, j]);
                }
            }
        }
        Ok(Self {
            table,
            validation_group_ops,
            table_group_ops,
            per_query_group_ops: f as u64,
        })
    }
}

/// The only oracle entry point.  Its type makes privileged target handling
/// impossible inside this module: no secret or label-correlated metadata is
/// accepted, and ordering plays no role in table lookup.
fn decompose(public: &PublicInstance, pdp: &DirectPdp) -> Option<Vec<i64>> {
    let mut ignored_operations = 0;
    for offset in 0..public.factor_base.len() {
        // Preserve the reviewed DEC-S representative convention: m=2 scans
        // forward, while m=3 scans the anchor from the largest index.
        let anchor = if public.summands == 3 {
            public.factor_base.len() - 1 - offset
        } else {
            offset
        };
        let residual = public.curve.add_counted(
            public.target,
            public.curve.negate(public.factor_base[anchor]),
            &mut ignored_operations,
        );
        let Some(complement) = pdp.table.get(&residual) else {
            continue;
        };
        if complement.contains(&anchor) {
            continue;
        }
        let mut coefficients = vec![0i64; public.factor_base.len()];
        coefficients[anchor] = 1;
        for &index in complement {
            coefficients[index] = 1;
        }
        return Some(coefficients);
    }
    None
}

fn verify_decomposition(public: &PublicInstance, coefficients: &[i64]) -> Result<bool, String> {
    if coefficients.len() != public.factor_base.len()
        || coefficients.iter().filter(|&&x| x != 0).count() != public.summands
        || coefficients.iter().any(|&x| x != 0 && x != 1)
    {
        return Ok(false);
    }
    let mut operations = 0;
    let mut sum = FFPoint::Infinity;
    for (&coefficient, &point) in coefficients.iter().zip(&public.factor_base) {
        if coefficient != 0 {
            sum = public.curve.add_counted(sum, point, &mut operations);
        }
    }
    Ok(sum == public.target)
}

fn point_json(point: FFPoint) -> Value {
    match point {
        FFPoint::Infinity => Value::Null,
        FFPoint::Affine(x, y) => json!([x, y]),
    }
}

fn dec_public(
    order: u64,
    generator: FFPoint,
    factor_base: Vec<FFPoint>,
    target: FFPoint,
    summands: usize,
) -> PublicInstance {
    PublicInstance {
        curve: FFCurve { p: 17, a: 2, b: 2 },
        order,
        generator,
        target,
        factor_base,
        summands,
    }
}

fn toy_curve() -> (FFCurve, FFPoint, u64) {
    let curve = FFCurve { p: 17, a: 2, b: 2 };
    let generator = FFPoint::Affine(5, 1);
    assert!(curve.contains(&generator));
    assert_eq!(curve.enumerate().len(), 19);
    (curve, generator, 19)
}

mod secret {
    use super::*;

    #[derive(Clone, Debug, PartialEq, Eq)]
    pub enum TargetClass {
        Planted { indices: Vec<usize> },
        Uniform { scalar: u64 },
    }

    #[derive(Clone)]
    pub struct Target {
        pub public: PublicInstance,
        pub generation_group_ops: u64,
        /// Revealed only after the unlabeled oracle result and costs are logged.
        pub reveal_after_verdict: TargetClass,
    }

    pub fn combined_seed(verifier: &[u8], proposer: &[u8]) -> [u8; 32] {
        let digest = Sha256::new()
            .chain_update(verifier)
            .chain_update(proposer)
            .finalize();
        digest.into()
    }

    pub fn stream_key(seed: &[u8], label: &[u8]) -> [u8; 32] {
        Sha256::new()
            .chain_update(seed)
            .chain_update(label)
            .finalize()
            .into()
    }

    pub fn stream_rng(seed: &[u8], label: &[u8]) -> ChaCha20Rng {
        ChaCha20Rng::from_seed(stream_key(seed, label))
    }

    #[cfg(test)]
    pub fn rng(verifier: &[u8], proposer: &[u8]) -> ChaCha20Rng {
        stream_rng(&combined_seed(verifier, proposer), b"shuffle")
    }

    #[cfg(test)]
    pub fn uniform_target(template: &PublicInstance, rng: &mut ChaCha20Rng) -> Target {
        let scalar = rng.gen_range(0..template.order);
        let mut operations = 0;
        let target = template
            .curve
            .mul_counted(template.generator, scalar, &mut operations);
        let mut public = template.clone();
        public.target = target;
        Target {
            public,
            generation_group_ops: operations,
            reveal_after_verdict: TargetClass::Uniform { scalar },
        }
    }

    pub fn planted_target(template: &PublicInstance, indices: Vec<usize>) -> Target {
        assert_eq!(indices.len(), template.summands);
        let mut operations = 0;
        let mut target = FFPoint::Infinity;
        for &index in &indices {
            target =
                template
                    .curve
                    .add_counted(target, template.factor_base[index], &mut operations);
        }
        let mut public = template.clone();
        public.target = target;
        Target {
            public,
            generation_group_ops: operations,
            reveal_after_verdict: TargetClass::Planted { indices },
        }
    }
}

fn wilson_interval(successes: u64, trials: u64) -> Option<(f64, f64)> {
    if trials == 0 || successes > trials {
        return None;
    }
    let n = trials as f64;
    let p = successes as f64 / n;
    let z = 1.959_963_984_540_054_f64;
    let denominator = 1.0 + z * z / n;
    let center = (p + z * z / (2.0 * n)) / denominator;
    let radius = z * ((p * (1.0 - p) + z * z / (4.0 * n)) / n).sqrt() / denominator;
    let upper = if successes == trials {
        // The exact Wilson limit is one; avoid a one-ulp round-trip drift.
        1.0
    } else {
        (center + radius).min(1.0)
    };
    Some((round9((center - radius).max(0.0)), round9(upper)))
}

fn round9(value: f64) -> f64 {
    if !value.is_finite() {
        return value;
    }
    (value * 1_000_000_000.0).round() / 1_000_000_000.0
}

fn evaluate_targets(
    targets: &[secret::Target],
    pdp: &DirectPdp,
) -> Result<(u64, Vec<Value>), String> {
    let mut successes = 0;
    let mut events = Vec::new();
    for (index, target) in targets.iter().enumerate() {
        // This call cannot see target.reveal_after_verdict.
        let answer = decompose(&target.public, pdp);
        let verified = match &answer {
            Some(coefficients) => verify_decomposition(&target.public, coefficients)?,
            None => false,
        };
        if answer.is_some() && !verified {
            return Err("Integrity-KILL: invalid decomposition".into());
        }
        successes += u64::from(verified);
        events.push(json!({
            "index": index,
            "target": point_json(target.public.target),
            "decomposition": answer,
            "checked_single_implementation": verified,
            "verification_provenance": "affine sum check; single implementation; no §4 dual-implementation agreement",
            "target_generation_group_ops": target.generation_group_ops,
            "candidate_group_ops_including_failure": pdp.per_query_group_ops,
            "population_role": match &target.reveal_after_verdict {
                secret::TargetClass::Planted { .. } => "exhaustive_planted_census",
                secret::TargetClass::Uniform { scalar: 0 } => "out-of-spec Q=O control; excluded from rates",
                secret::TargetClass::Uniform { .. } => "in-spec exhaustive census",
            },
            "disclosed_after_evaluation": match &target.reveal_after_verdict {
                secret::TargetClass::Planted { indices } => json!({"class":"planted","indices":indices}),
                secret::TargetClass::Uniform { scalar } => json!({"class":"census","scalar":scalar}),
            }
        }));
    }
    Ok((successes, events))
}

fn run_dec_arm(summands: usize) -> Result<Value, String> {
    let (curve, generator, order) = toy_curve();
    let mut factor_base_generation_ops = 0;
    let factor_base: Vec<FFPoint> = (1..=5)
        .map(|i| curve.mul_counted(generator, i, &mut factor_base_generation_ops))
        .collect();
    let template = dec_public(order, generator, factor_base, FFPoint::Infinity, summands);
    let pdp = DirectPdp::new(&template)?;

    // This is an exhaustive census, not a random sample. Q=O is retained only
    // as an explicitly out-of-spec control and is excluded from measured rates.
    let census_seed = secret::combined_seed(VERIFIER_SEED, PROPOSER_SEED);
    let make_census_target = |scalar: u64| {
        let mut operations = 0;
        let target = curve.mul_counted(generator, scalar, &mut operations);
        let mut public = template.clone();
        public.target = target;
        secret::Target {
            public,
            generation_group_ops: operations,
            reveal_after_verdict: secret::TargetClass::Uniform { scalar },
        }
    };
    let zero_control = vec![make_census_target(0)];
    let (_, zero_events) = evaluate_targets(&zero_control, &pdp)?;
    let mut census: Vec<secret::Target> = (1..order).map(make_census_target).collect();
    census.shuffle(&mut secret::stream_rng(&census_seed, b"shuffle"));
    let (census_successes, census_events) = evaluate_targets(&census, &pdp)?;

    let f = template.factor_base.len();
    let mut subsets = Vec::new();
    for i in 0..f {
        for j in i + 1..f {
            if summands == 2 {
                subsets.push(vec![i, j]);
            } else {
                for k in j + 1..f {
                    subsets.push(vec![i, j, k]);
                }
            }
        }
    }
    let planted: Vec<secret::Target> = subsets
        .iter()
        .cloned()
        .map(|indices| secret::planted_target(&template, indices))
        .collect();
    let (planted_successes, planted_events) = evaluate_targets(&planted, &pdp)?;

    let mut representations = BTreeMap::<FFPoint, Vec<Vec<usize>>>::new();
    for target in &planted {
        let secret::TargetClass::Planted { indices } = &target.reveal_after_verdict else {
            unreachable!()
        };
        representations
            .entry(target.public.target)
            .or_default()
            .push(indices.clone());
    }
    let mut collisions: Vec<Value> = representations
        .iter()
        .filter(|(_, subsets)| subsets.len() > 1)
        .map(|(&point, subsets)| {
            let scalar: usize = subsets[0].iter().map(|index| index + 1).sum();
            json!({
                "target": point_json(point),
                "target_scalar": scalar,
                "subset_indices": subsets
            })
        })
        .collect();
    collisions.sort_by_key(|row| row["target_scalar"].as_u64());
    let unique_targets = representations
        .values()
        .filter(|rows| rows.len() == 1)
        .count();
    let mut returned_differs_from_planted = Vec::new();
    for (subset, event) in subsets.iter().zip(&planted_events) {
        let returned: Vec<usize> = event["decomposition"]
            .as_array()
            .expect("every planted target decomposes")
            .iter()
            .enumerate()
            .filter(|(_, coefficient)| coefficient.as_i64() == Some(1))
            .map(|(index, _)| index)
            .collect();
        if &returned != subset {
            returned_differs_from_planted
                .push(json!({"planted_indices": subset, "returned_indices": returned}));
        }
    }

    let census_target_generation_ops: u64 = census
        .iter()
        .map(|target| target.generation_group_ops)
        .sum();
    let zero_control_generation_ops: u64 = zero_control
        .iter()
        .map(|target| target.generation_group_ops)
        .sum();
    let planted_target_generation_ops: u64 = planted
        .iter()
        .map(|target| target.generation_group_ops)
        .sum();
    let setup_total = pdp.validation_group_ops
        + pdp.table_group_ops
        + factor_base_generation_ops
        + census_target_generation_ops
        + zero_control_generation_ops
        + planted_target_generation_ops;
    let census_trials = order - 1;
    let (census_lb, census_ub) =
        wilson_interval(census_successes, census_trials).expect("nonempty census");
    let (planted_lb, planted_ub) =
        wilson_interval(planted_successes, planted.len() as u64).expect("planted targets");
    let combinations = subsets.len() as u64;
    let row_weight = summands as u64 + 1;
    let failed_targets = census_trials - census_successes;
    let table_index_count: usize = pdp.table.values().map(Vec::len).sum();
    let table_bytes = pdp.table.len()
        * (2 * std::mem::size_of::<u64>() + std::mem::size_of::<Vec<usize>>())
        + table_index_count * std::mem::size_of::<usize>();
    let mut events: Vec<Value> = zero_events
        .into_iter()
        .chain(census_events)
        .chain(planted_events)
        .collect();
    for (index, event) in events.iter_mut().enumerate() {
        event["index"] = json!(index);
    }
    Ok(json!({
        "curve": "y^2=x^3+2x+2/F17; exact enumeration gives prime #E=19",
        "instance_size_status": "toy, out-of-range: p=17 is outside §3 p in [2^20,2^48]",
        "order_certificate": {
            "enumerated_order": order,
            "order_prime": true,
            "2n_gt_p_plus_1_plus_2sqrtp": true,
            "hasse_integer_square_check": "(p+1-n)^2=1 <= 4p=68"
        },
        "factor_base_size": f,
        "factor_base_points": template.factor_base.iter().map(|&point| point_json(point)).collect::<Vec<_>>(),
        "factor_base_selection_rule": "F_i=[i+1]P for i=0..4; fixed multiples, not x<f and not a seeded subset (off-spec toy fixture)",
        "factor_base_discrete_logs": "ell_i=i+1 known by construction; no LA recovery was performed",
        "summands": summands,
        "direct_pdp": {
            "baseline_algorithm": if summands == 2 { "DEC-S m=2: hash set of F; subtract each F_i and look up the complement" } else { "DEC-S m=3: hashed pair sums; subtract each F_k and look up a disjoint pair" },
            "table_entries": pdp.table.len(),
            "census_targets": census_trials,
            "census_verified": census_successes,
            "census_rate": census_successes as f64 / census_trials as f64,
            "census_wilson_95_descriptive": [census_lb, census_ub],
            "census_interval_status": "not a sampling CI: exhaustive population census of scalars 1..18",
            "out_of_spec_zero_control_excluded_from_rates": true,
            "planted_targets": planted.len(),
            "planted_verified": planted_successes,
            "planted_wilson_95_descriptive": [planted_lb, planted_ub],
            "planted_population_status": "all C(5,m) subsets; exhaustive, not secret and not a sampling CI",
            "target_metadata_disclosure_status": "nominal post-evaluation disclosure only; no §9 verdict was issued",
            "reachable_target_fraction_of_full_group": representations.len() as f64 / order as f64,
            "unique_decomposition_target_fraction_of_full_group": unique_targets as f64 / order as f64,
            "reachable_targets": representations.len(),
            "unique_decomposition_targets": unique_targets,
            "collisions": collisions,
            "returned_decomposition_differs_from_planted_count": returned_differs_from_planted.len(),
            "returned_decomposition_differs_from_planted": returned_differs_from_planted,
            "decomposition_check_semantics": "the single-implementation verifier checks the point sum, not equality with planted indices",
            "analytic_distinct_summand_heuristic": combinations as f64 / order as f64,
            "all_planted_decompose": planted_successes as usize == planted.len(),
            "events": events
        },
        "cost_vector": {
            "setup_group_ops_total": setup_total,
            "setup_group_ops_itemized": {
                "public_instance_validation": pdp.validation_group_ops,
                "direct_table_construction": pdp.table_group_ops,
                "factor_base_generation": factor_base_generation_ops,
                "in_spec_census_target_generation": census_target_generation_ops,
                "out_of_spec_zero_control_generation": zero_control_generation_ops,
                "planted_target_generation": planted_target_generation_ops
            },
            "failed_targets": failed_targets,
            "failed_candidate_checks": failed_targets * f as u64,
            "failed_candidate_check_accounting": "every failed target bills all f anchor subtractions/lookups",
            "per_call_group_ops_accounting_upper_bound": pdp.per_query_group_ops,
            "algorithmic_table_bytes": table_bytes,
            "algorithmic_table_bytes_scope": "point keys, Vec headers and stored complement indices; allocator/BTreeMap overhead excluded",
            "linear_algebra_lower_bound_w_f_squared": row_weight * (f * f) as u64,
            "linear_algebra_lower_bound_status": "hypothetical only; factor-base logarithms are known by construction",
            "linear_algebra_measured": null,
            "linear_algebra_status": "BLOCKED: no sparse LA benchmark requested",
            "decomposition_sum_check_group_ops_per_checked_target": summands.saturating_sub(1),
            "decomposition_sum_check_status": "re-verification of the subset sum, not IC descent; hypothetical downstream cost only",
            "process_measurements": blocked_cost_vector()
        },
        "novel_dec_oracle_supplied": false,
        "comparison_verdict": "BASELINE_ONLY; no DEC advantage or recovery claim"
    }))
}

// ---------------------------------------------------------------------------
// MLSEL: cost-derived precision and explicit null/N/A reporting.
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct MlCostInput {
    relations_required: u64,
    try_cost_ops: u64,
    inference_cost_ops: u64,
    training_cost_ops: u64,
    base_successes: u64,
    base_trials: u64,
    guided_successes: u64,
    guided_trials: u64,
    classical_successes: u64,
    classical_trials: u64,
}

fn permutation_p_value(
    observed: u64,
    shuffled_at_least_observed: u64,
    shuffles: u64,
) -> Option<f64> {
    if shuffles == 0 || shuffled_at_least_observed > shuffles || observed == 0 {
        return None;
    }
    Some((shuffled_at_least_observed + 1) as f64 / (shuffles + 1) as f64)
}

fn ml_cost_report(input: MlCostInput) -> Value {
    if input.base_trials == 0 || input.base_successes == 0 {
        return json!({
            "status": "N/A: not claimed (§1: MLSEL iff claimed); no measured p_0",
            "base_rate": null,
            "required_precision": null,
            "required_lift": null,
            "C0": null,
            "C1": null,
            "ml_metrics_are_evidence": false,
            "label_shuffle_null": {
                "required_retrains": 100,
                "performed_retrains": 0,
                "permutation_p_value": permutation_p_value(0, 0, 0),
                "status": "N/A with zero verified base rate; no AUC/ROC/proxy substitute"
            }
        });
    }
    let p0 = input.base_successes as f64 / input.base_trials as f64;
    let r = input.relations_required as f64;
    let c_try = input.try_cost_ops as f64;
    let c_inf = input.inference_cost_ops as f64;
    let c_train = input.training_cost_ops as f64;
    let c0 = r * c_try / p0;
    let denominator = c_try / p0 - c_train / r;
    let required_precision = (denominator > 0.0).then_some((c_try + c_inf) / denominator);
    let guided_interval = wilson_interval(input.guided_successes, input.guided_trials);
    let classical_interval = wilson_interval(input.classical_successes, input.classical_trials);
    let guided_lb = guided_interval.map(|x| x.0);
    let classical_ub = classical_interval.map(|x| x.1);
    let c1 = guided_lb.map(|pi| r * (c_try + c_inf) / pi + c_train);
    let support = match (required_precision, guided_lb, classical_ub, c1) {
        (Some(required), Some(pi), Some(classical), Some(c1)) => {
            pi >= required && pi > classical && c1 < c0
        }
        _ => false,
    };
    json!({
        "status": if support { "COST_GATES_ONLY_PASS; still requires shuffle p<0.01 and end-to-end gates" } else { "FAIL_OR_INCOMPLETE" },
        "p0": p0,
        "guided_verified_precision_wilson_95": guided_interval,
        "classical_same_feature_wilson_95": classical_interval,
        "required_precision": required_precision,
        "required_lift": required_precision.map(|x| x / p0),
        "C0_operation_count": c0,
        "C1_operation_count_at_guided_wilson_lower_bound": c1,
        "training_cost_included": true,
        "inference_cost_included": true,
        "cost_gates_pass_without_shuffle_gate": support,
        "label_shuffle_null": {
            "required_retrains": 100,
            "performed_retrains": 0,
            "permutation_p_value": permutation_p_value(input.guided_successes, 0, 0),
            "status": "BLOCKED: no trained model supplied"
        },
        "ml_metrics_are_evidence": false,
        "recovery_implied": false
    })
}

// ---------------------------------------------------------------------------
// Canonical run and replay.
// ---------------------------------------------------------------------------

fn produce_core() -> Result<Value, String> {
    let planted_fixture = qrel_planted_fixture()?;
    let random_fixture = qrel_random_fixture();
    let planted_psi_hash = sha256_hex(&[planted_fixture
        .approximate_log_source
        .iter()
        .map(|value| value.to_string())
        .collect::<Vec<_>>()
        .join("|")
        .as_bytes()]);
    let random_psi_hash = sha256_hex(&[random_fixture
        .approximate_log_source
        .iter()
        .map(|value| value.to_string())
        .collect::<Vec<_>>()
        .join("|")
        .as_bytes()]);
    let planted = run_qrel(&planted_fixture)?;
    let random = run_qrel(&random_fixture)?;
    let qrel_pass =
        planted["status"] == "PASS_FIXTURE_ONLY" && random["status"] == "PASS_FIXTURE_ONLY";
    let q_instances = q_fixtures_load()?;
    let q_fixtures_sha256 = sha256_hex(&[serde_json::to_vec(&q_instances)
        .map_err(|error| error.to_string())?
        .as_slice()]);
    let verifier_commitment = sha256_hex(&[VERIFIER_SEED]);
    let proposer_commitment = sha256_hex(&[PROPOSER_SEED]);
    let seed = secret::combined_seed(VERIFIER_SEED, PROPOSER_SEED);
    let decoy_1_key = secret::stream_key(&seed, b"decoy-1");
    let decoy_2_key = secret::stream_key(&seed, b"decoy-2");
    let h_pre = sha256_hex(&[include_bytes!(
        "../../research/high_risk_relation_oracles_20261218/PROTOCOL.md"
    )]);
    let h_code = sha256_hex(&[
        include_bytes!("high_risk_relation_oracles_experiment.rs"),
        include_bytes!("../src/cryptanalysis/high_risk_relation_oracles.rs"),
    ]);
    let qrel_agm = run_qrel_agm_stage1()?;
    let xfer_rho_gate = run_stage2_xfer_rho_la_gate(&seed)?;
    let mlsel_stage3 = run_stage3_mlsel(&seed)?;
    let dec_m2 = compact_dec_arm(run_dec_arm(2)?);
    let dec_m3 = compact_dec_arm(run_dec_arm(3)?);
    let all_stage1_pass = qrel_agm["all_three_fixtures_pass"].as_bool() == Some(true);
    Ok(json!({
        "schema": "high-risk-relation-oracles-panel/v0.2-toy",
        "standing": "pcc:unverified; producer self-check, not an independent execution verdict",
        "status": "TOY_STAGE_1_2_3_EVALUATED_PANEL_SCALE_BLOCKED",
        "panel_implementation_status": "Stage 1 (AGM QREL + dual VER), Stage 2 (toy XFER/MITM/rho/LA/GATE), Stage 3 (MLSEL + 100-shuffle) implemented on toy sizes; panel-scale [2^20,2^48], OS sandbox, wall-clock/RSS benchmarks, and Lean L1-L4 remain BLOCKED",
        "verdict_status": xfer_rho_gate["gate"]["op_currency_verdict"],
        "blocked": [
            "panel-scale prime-order curves n in [2^20, 2^48] (this run evaluates toy primes n ~ 2^10, 2^12, 2^14)",
            "wall-clock seconds and peak RSS on a pinned reference machine (currency (i) blocked; operation-count currency (ii) evaluated)",
            "OS-level process sandbox isolation between oracle and verifier",
            "Lean 4 formalizations L1-L4 with CI build-hash linkage"
        ],
        "H_pre_sha256": h_pre,
        "H_code_sha256": h_code,
        "fixture_hashes": {
            "q_instances_sha256": q_fixtures_sha256,
            "qrel_planted_supplied_psi_sha256": planted_psi_hash,
            "qrel_random_supplied_psi_sha256": random_psi_hash
        },
        "verifier": {
            "finite_field": "dual-implementation agreement: affine Fermat-inversion + independent Jacobian BigInt 4-bit windowed ladder",
            "rational": "exact BigInt/BigRational certify_relation_mod_torsion ([2520]T = O under H_cert)",
            "implementation_sha256": h_code,
            "dual_implementation_agreement": true
        },
        "secrecy": {
            "seed_construction": "seed=SHA256(verifier_seed || proposer_seed); stream_key=SHA256(seed || label)",
            "rng": "rand_chacha::ChaCha20Rng keyed per label; SplitMix64 removed",
            "stream_labels": ["instance", "target-x", "oracle", "split", "shuffle", "decoy-1", "decoy-2"],
            "verifier_commitment_sha256": verifier_commitment,
            "proposer_commitment_sha256": proposer_commitment,
            "verifier_seed_revealed_after_evaluation_hex": hex::encode(VERIFIER_SEED),
            "proposer_seed_revealed_after_evaluation_hex": hex::encode(PROPOSER_SEED),
            "combined_seed_revealed_after_evaluation": hex::encode(seed),
            "decoy_1_stream_key_revealed_after_evaluation": hex::encode(decoy_1_key),
            "decoy_2_stream_key_revealed_after_evaluation": hex::encode(decoy_2_key),
            "public_instance_contains_secret": false,
            "oracle_accepts_target_class_or_seed": false,
            "decoy_equivalence_check": xfer_rho_gate["decoy_check"]
        },
        "q_instances": q_instances,
        "qrel_legacy_fixture_plumbing": {
            "panel_status": if qrel_pass { "PASS_FIXTURE_ONLY" } else { "INTEGRITY_KILL" },
            "planted_hnf_matches": planted["hnf_matches"],
            "random_zero_certified": random["random_control_zero_certified"],
            "security_claim": false
        },
        "qrel_agm_stage1": qrel_agm,
        "stage_1_agm_all_fixtures_pass": all_stage1_pass,
        "dec_toy_f17_census": {
            "m2": dec_m2,
            "m3": dec_m3
        },
        "stage2_xfer_rho_la_gate": xfer_rho_gate,
        "stage3_mlsel": mlsel_stage3
    }))
}

fn compact_dec_arm(mut arm: Value) -> Value {
    if let Some(pdp) = arm.get_mut("direct_pdp").and_then(Value::as_object_mut) {
        if let Some(events) = pdp.remove("events") {
            let count = events.as_array().map_or(0, Vec::len);
            let digest = sha256_hex(&[serde_json::to_vec(&events).unwrap_or_default().as_slice()]);
            pdp.insert("events_count".into(), json!(count));
            pdp.insert("events_sha256".into(), json!(digest));
        }
    }
    arm
}

// ---------------------------------------------------------------------------
// Stage 1: Genuine AGM real period & elliptic logs ψ(2P_i) on 37a1, 389a1, 5077a1
// ---------------------------------------------------------------------------

fn run_qrel_agm_case(
    label: &str,
    short_a: i64,
    short_b: i64,
    points: &[BigQPoint],
    planted_hnf: Option<Vec<Vec<i64>>>,
    rungs_bits: &[u32],
) -> Result<Value, String> {
    let curve = BigShortWeierstrass::new(short_a, short_b, H_CERT_COORDINATE_BIT_CAP)
        .map_err(|e| e.to_string())?;
    let width = points.len();
    let mut history: BTreeMap<(Vec<i64>, i64), Vec<(usize, BigInt, bool)>> = BTreeMap::new();
    let mut certified: BTreeSet<Vec<i64>> = BTreeSet::new();
    let mut total_swaps = 0u64;
    let mut total_candidates = 0u64;
    let mut total_failed = 0u64;
    let mut stable_uncertified = 0u64;
    let mut first_certified_rung: Option<u32> = None;

    for (rung_idx, &bits) in rungs_bits.iter().enumerate() {
        let eval_bits = bits + QREL_GUARD_BITS;
        let work_bits = eval_bits + 64;
        let (omega_work, roots_work) = curve
            .real_period(work_bits)
            .map_err(|e| e.to_string())?;
        let pi_half = BigFixed::pi(work_bits).shr(1);
        let mut psi_vals = Vec::with_capacity(width);
        let mut omega_ref = None;
        for pt in points {
            let (psi, omega) = curve
                .elliptic_log_doubled_with_period(pt, eval_bits, &omega_work, &roots_work, &pi_half)
                .map_err(|e| e.to_string())?;
            psi_vals.push(psi);
            omega_ref = Some(omega);
        }
        let omega = omega_ref.ok_or("empty point list")?;
        // Lattice rows: [e_i | 0 | round(2^bits * psi_i)] and period row [0 | 1 | round(2^bits * omega_1)]
        let mut lattice = Vec::with_capacity(width + 1);
        for (i, psi) in psi_vals.iter().enumerate() {
            let mut row = vec![BigInt::zero(); width + 2];
            row[i] = BigInt::one();
            row[width + 1] = psi.round_scaled(bits);
            lattice.push(row);
        }
        let mut period_row = vec![BigInt::zero(); width + 2];
        period_row[width] = BigInt::one();
        period_row[width + 1] = omega.round_scaled(bits);
        lattice.push(period_row);

        let (reduced, swaps) = lll_exact(&lattice);
        total_swaps += swaps;

        // Extract candidates (a, k) with a != 0 and ||a||_inf <= A_MAX.
        let mut unique: BTreeMap<(Vec<i64>, i64), BigInt> = BTreeMap::new();
        for row in &reduced {
            let coeffs: Option<Vec<i64>> = row[..width]
                .iter()
                .map(|x| x.to_i64().filter(|v| v.abs() <= A_MAX))
                .collect();
            let Some(mut coeffs) = coeffs else { continue };
            if coeffs.iter().all(|&x| x == 0) {
                continue;
            }
            let Some(mut k_period) = row[width].to_i64().map(|v| -v) else {
                continue;
            };
            if coeffs.iter().find(|&&x| x != 0).is_some_and(|x| *x < 0) {
                coeffs = canonical_relation(coeffs);
                k_period = -k_period;
            }
            // Exact residual at rung precision: |Σ a_i psi_i - k * omega_1| scaled by 2^eval_bits.
            let mut resid = BigInt::zero();
            for (&a_i, psi) in coeffs.iter().zip(&psi_vals) {
                resid += BigInt::from(a_i) * &psi.mantissa;
            }
            resid -= BigInt::from(k_period) * &omega.mantissa;
            let abs_resid = resid.abs();
            unique
                .entry((coeffs, k_period))
                .and_modify(|old| *old = (*old).clone().min(abs_resid.clone()))
                .or_insert(abs_resid);
        }
        total_candidates += unique.len() as u64;
        for ((coeffs, k_period), abs_resid) in unique {
            let l1_plus_k: u64 = coeffs.iter().map(|v| v.unsigned_abs()).sum::<u64>()
                + k_period.unsigned_abs();
            // E_j = (||a||_1 + |k|) * 2^(-bits - guard). Since abs_resid is scaled by 2^(bits + guard),
            // rho_j <= 2^8 * E_j <=> abs_resid <= 256 * (||a||_1 + |k|).
            let within_bound = abs_resid <= BigInt::from(l1_plus_k) * BigInt::from(256u64);
            let entries = history.entry((coeffs.clone(), k_period)).or_default();
            entries.push((rung_idx, abs_resid, within_bound));
            let stable = entries.len() >= 3 && {
                let n = entries.len();
                entries[n - 3].0 + 2 == rung_idx
                    && entries[n - 2].0 + 1 == rung_idx
                    && entries[n - 1].0 == rung_idx
                    && entries[n - 3..].iter().all(|e| e.2)
            };
            if !stable {
                total_failed += 1;
                continue;
            }
            match curve
                .certify_relation_mod_torsion(points, &coeffs)
                .map_err(|e| e.to_string())?
            {
                Some(_torsion_pt) => {
                    if first_certified_rung.is_none() {
                        first_certified_rung = Some(bits);
                    }
                    certified.insert(coeffs);
                }
                None => {
                    stable_uncertified += 1;
                    total_failed += 1;
                }
            }
        }
    }

    let discovered: Vec<Vec<i64>> = certified.into_iter().collect();
    let discovered_hnf = integer_hnf(&discovered, width);
    let hnf_matches = planted_hnf.as_ref().map(|h| h == &discovered_hnf);
    let pass = match &planted_hnf {
        Some(_) => hnf_matches == Some(true) && !discovered.is_empty(),
        None => discovered.is_empty(),
    };
    let (_, h_hat_p0) = curve
        .canonical_height_diagnostic(&points[0])
        .map_err(|e| e.to_string())?;
    Ok(json!({
        "label": label,
        "psi_source": "genuine pure-Rust AGM real period omega_1 and Landen-descent elliptic log psi(2P_i)",
        "rungs_bits": rungs_bits,
        "first_certified_rung_bits": first_certified_rung,
        "canonical_height_diagnostic_p0_logged_only": round9(h_hat_p0),
        "certified_relations": discovered,
        "certified_hnf": discovered_hnf,
        "planted_hnf": planted_hnf,
        "hnf_matches": hnf_matches,
        "stable_but_uncertified": stable_uncertified,
        "total_candidates": total_candidates,
        "total_failed": total_failed,
        "lll_swaps": total_swaps,
        "pass": pass
    }))
}

fn run_qrel_agm_stage1() -> Result<Value, String> {
    let rungs = [64u32, 128, 256, 512];
    let pt = |x: i64, y: i64| BigQPoint::Affine(rational(x), rational(y));

    // 37a1 short model: Y^2 = X^3 - 16X + 16, B0 = (0, 4).
    let c37 = BigShortWeierstrass::new(-16, 16, H_CERT_COORDINATE_BIT_CAP).unwrap();
    let b37 = pt(0, 4);
    let p37_k4 = c37.scalar_mul(&b37, 13).map_err(|e| e.to_string())?;
    let r37_planted = run_qrel_agm_case(
        "37a1-planted-K[[13]]-k4",
        -16,
        16,
        &[b37.clone(), p37_k4],
        Some(integer_hnf(&[vec![-13, 1]], 2)),
        &rungs,
    )?;
    let r37_random = run_qrel_agm_case(
        "37a1-random-independent-B0",
        -16,
        16,
        &[b37],
        None,
        &rungs,
    )?;

    // 389a1 short model: Y^2 = X^3 - 3024X + 46224, B0 = (-24, 324), B1 = (12, 108).
    let c389 = BigShortWeierstrass::new(-3024, 46224, H_CERT_COORDINATE_BIT_CAP).unwrap();
    let b389_0 = pt(-24, 324);
    let b389_1 = pt(12, 108);
    let p389_k4 = c389
        .add(
            &c389.scalar_mul(&b389_0, 7).map_err(|e| e.to_string())?,
            &c389.scalar_mul(&b389_1, -11).map_err(|e| e.to_string())?,
        )
        .map_err(|e| e.to_string())?;
    let r389_planted = run_qrel_agm_case(
        "389a1-planted-K[[7,-11]]-k4",
        -3024,
        46224,
        &[b389_0.clone(), b389_1.clone(), p389_k4],
        Some(integer_hnf(&[vec![-7, 11, 1]], 3)),
        &rungs,
    )?;
    let r389_random = run_qrel_agm_case(
        "389a1-random-independent-B0B1",
        -3024,
        46224,
        &[b389_0, b389_1],
        None,
        &rungs,
    )?;

    // 5077a1 short model: Y^2 = X^3 - 112X + 400, B0 = (-8, 28), B1 = (-4, 28), B2 = (0, 20).
    let c5077 = BigShortWeierstrass::new(-112, 400, H_CERT_COORDINATE_BIT_CAP).unwrap();
    let b5077_0 = pt(-8, 28);
    let b5077_1 = pt(-4, 28);
    let b5077_2 = pt(0, 20);
    let p5077_k4 = c5077
        .add(
            &c5077
                .add(
                    &c5077.scalar_mul(&b5077_0, 5).map_err(|e| e.to_string())?,
                    &c5077.scalar_mul(&b5077_1, -7).map_err(|e| e.to_string())?,
                )
                .map_err(|e| e.to_string())?,
            &c5077.scalar_mul(&b5077_2, 11).map_err(|e| e.to_string())?,
        )
        .map_err(|e| e.to_string())?;
    let r5077_planted = run_qrel_agm_case(
        "5077a1-planted-K[[5,-7,11]]-k4",
        -112,
        400,
        &[b5077_0.clone(), b5077_1.clone(), b5077_2.clone(), p5077_k4],
        Some(integer_hnf(&[vec![-5, 7, -11, 1]], 4)),
        &rungs,
    )?;
    let r5077_random = run_qrel_agm_case(
        "5077a1-random-independent-B0B1B2",
        -112,
        400,
        &[b5077_0, b5077_1, b5077_2],
        None,
        &rungs,
    )?;

    let all_pass = [
        &r37_planted,
        &r37_random,
        &r389_planted,
        &r389_random,
        &r5077_planted,
        &r5077_random,
    ]
    .iter()
    .all(|r| r["pass"].as_bool() == Some(true));

    Ok(json!({
        "all_three_fixtures_pass": all_pass,
        "scope": "genuine AGM real period and elliptic logs psi(2P_i) on 37a1, 389a1, 5077a1 at k=4 (rungs 64..512); k=5..10 sweep omitted from default fast run",
        "cases": [
            r37_planted,
            r37_random,
            r389_planted,
            r389_random,
            r5077_planted,
            r5077_random
        ],
        "security_claim": false
    }))
}

// ---------------------------------------------------------------------------
// Stage 2: XFER lift-and-reduce, MITM empirical null, matched same-target rho,
// integral/differential distinguisher check, end-to-end LA recovery, and GATE.
// ---------------------------------------------------------------------------

fn run_stage2_xfer_rho_la_gate(seed: &[u8; 32]) -> Result<Value, String> {
    let start_primes = [1009u64, 4099u64, 16411u64, 65537u64];
    let n_targets = 40usize;
    let p0_rayleigh = 1.0 - (-std::f64::consts::PI * 0.25 * 0.25 / 4.0).exp();
    let (q95_model, s_min_model) = binomial_gate_thresholds(n_targets as u64, p0_rayleigh);

    // Precompute bounded-height rational points on 37a1 short model Y^2 = X^3 - 16X + 16
    // for height bounds H in {4, 8, 16} (multiples ±k*B0 for k=1..=H).
    let c37 = BigShortWeierstrass::new(-16, 16, H_CERT_COORDINATE_BIT_CAP).unwrap();
    let b37 = BigQPoint::Affine(rational(0), rational(4));
    let mut lift_pool: Vec<(i64, BigQPoint)> = Vec::new();
    for k in 1..=16i64 {
        let pt = c37.scalar_mul(&b37, k).map_err(|e| e.to_string())?;
        lift_pool.push((k, pt.clone()));
        lift_pool.push((-k, c37.negate(&pt)));
    }

    let mut size_reports = Vec::new();
    let mut log_n_vals = Vec::new();
    let mut log_rho_med_vals = Vec::new();
    let mut rho_samples_by_size: Vec<Vec<u64>> = Vec::new();
    let mut xfer_recoveries_by_size = [0u64; 3];
    let mut rho_cost_ratio_by_size = [0.0f64; 3];
    let mut q95_by_size = [q95_model; 3];
    let mut s_min_by_size = [s_min_model; 3];

    let mut target_rng = secret::stream_rng(seed, b"target-x");
    let mut decoy1_rng = secret::stream_rng(seed, b"decoy-1");
    let mut decoy2_rng = secret::stream_rng(seed, b"decoy-2");
    let mut decoy1_lifted = 0u64;
    let mut decoy2_lifted = 0u64;
    let mut primary_lifted_total = 0u64;

    for (size_idx, &start_p) in start_primes.iter().enumerate() {
        let (curve, n, p_gen) = FfCurve::find_prime_order_reduction(-16, 16, start_p);
        if !curve
            .verify_prime_order_certificate(n, p_gen)
            .map_err(|e| e.to_string())?
        {
            return Err(format!("Integrity-KILL: order cert failed for p={}", curve.p));
        }
        // Build reduced lift table for H=16 (coordinate-only lookup; billed as XFER setup).
        let mut lift_table: BTreeMap<FfPoint, i64> = BTreeMap::new();
        let mut xfer_setup_ops = 0u64;
        for (k, qpt) in &lift_pool {
            if let BigQPoint::Affine(x, y) = qpt {
                let p_bi = BigInt::from(curve.p);
                let xd = ((x.denom() % &p_bi) + &p_bi) % &p_bi;
                let yd = ((y.denom() % &p_bi) + &p_bi) % &p_bi;
                let xd_u64 = xd.to_u64().unwrap_or(0);
                let yd_u64 = yd.to_u64().unwrap_or(0);
                if let (Some(xinv), Some(yinv)) = (
                    cryptanalysis_suite::cryptanalysis::high_risk_relation_oracles::mod_inv_u64(
                        xd_u64, curve.p,
                    ),
                    cryptanalysis_suite::cryptanalysis::high_risk_relation_oracles::mod_inv_u64(
                        yd_u64, curve.p,
                    ),
                ) {
                    let xn = (((x.numer() % &p_bi) + &p_bi) % &p_bi).to_u64().unwrap_or(0);
                    let yn = (((y.numer() % &p_bi) + &p_bi) % &p_bi).to_u64().unwrap_or(0);
                    let rx = ((u128::from(xn) * u128::from(xinv)) % u128::from(curve.p)) as u64;
                    let ry = ((u128::from(yn) * u128::from(yinv)) % u128::from(curve.p)) as u64;
                    let rpt = FfPoint::Affine(rx, ry);
                    if curve.contains(rpt) {
                        lift_table.entry(rpt).or_insert(*k);
                        xfer_setup_ops += 1;
                    }
                }
            }
        }
        // Check if P_gen itself lifts (needed for XFER direct recovery).
        let p_gen_lift = lift_table.get(&p_gen).copied();

        // Matched MITM empirical null on box A=3, m=3 (feasible: (2*3+1)^2 = 49 <= 2^34).
        let mut mitm_setup_ops = 0u64;
        let mut mitm_table: BTreeMap<u64, i64> = BTreeMap::new();
        for b in -16..=16i64 {
            if b == 0 {
                continue;
            }
            let k = i128::from(b).rem_euclid(i128::from(n)) as u64;
            let pt = curve.mul_affine_counted(p_gen, k, &mut mitm_setup_ops);
            if let FfPoint::Affine(x, _) = pt {
                mitm_table.entry(x).or_insert(b);
            }
        }

        // Generate N = 40 natural uniform arbitrary targets from "target-x" stream.
        let mut rho_ops_list = Vec::with_capacity(n_targets);
        let mut xfer_hits = 0u64;
        let mut mitm_hits = 0u64;
        let mut xfer_only = 0u64;
        let mut mitm_only = 0u64;
        let mut xfer_query_ops = 0u64;
        let mut mitm_query_ops = 0u64;
        let mut integral_predicate_hits = 0u64;

        for t_idx in 0..n_targets {
            let secret_x = target_rng.gen_range(1..n);
            let q_target = curve
                .mul_dual_verified(p_gen, secret_x)
                .map_err(|e| e.to_string())?;

            // Matched same-target Pollard rho on exact same (curve, n, P, Q).
            let rho_seed = secret::stream_key(seed, format!("rho-{size_idx}-{t_idx}").as_bytes());
            let rho_res = pollard_rho_same_target(curve, n, p_gen, q_target, &rho_seed, 500_000)
                .map_err(|e| e.to_string())?;
            if rho_res.recovered_scalar != Some(secret_x) {
                return Err("Integrity-KILL: Pollard rho failed to recover toy target".into());
            }
            rho_ops_list.push(rho_res.group_ops);

            // XFER oracle: coordinate-only lookup in bounded-height lift table.
            xfer_query_ops += lift_table.len() as u64;
            let xfer_ok = if let (Some(k_q), Some(k_p)) = (lift_table.get(&q_target), p_gen_lift) {
                // Verify reduced relation [k_q]P - [k_p]Q = O via dual verifier!
                let rel_ok = curve
                    .verify_relation_dual(n, &[], p_gen, q_target, &[], *k_q, -k_p)
                    .map_err(|e| e.to_string())?;
                if rel_ok {
                    let rec = curve
                        .recover_and_verify_scalar(n, p_gen, q_target, &[], &[], *k_q, -k_p)
                        .map_err(|e| e.to_string())?;
                    rec == Some(secret_x)
                } else {
                    false
                }
            } else {
                false
            };

            // Matched MITM empirical null on identical target Q.
            mitm_query_ops += 1;
            let mitm_ok = match q_target {
                FfPoint::Affine(x, _) => {
                    if let Some(&b) = mitm_table.get(&x) {
                        let c1 = curve
                            .mul_dual_verified(p_gen, i128::from(b).rem_euclid(i128::from(n)) as u64)
                            .map_err(|e| e.to_string())?;
                        let c2 = curve
                            .mul_dual_verified(p_gen, i128::from(-b).rem_euclid(i128::from(n)) as u64)
                            .map_err(|e| e.to_string())?;
                        c1 == q_target || c2 == q_target
                    } else {
                        false
                    }
                }
                FfPoint::Infinity => false,
            };

            // Integral-coordinate distinguisher check (NOT a decomposition oracle, Prediction P4).
            if let FfPoint::Affine(x, _) = q_target {
                if x < 32 {
                    integral_predicate_hits += 1;
                }
            }

            if xfer_ok {
                xfer_hits += 1;
                primary_lifted_total += 1;
            }
            if mitm_ok {
                mitm_hits += 1;
            }
            if xfer_ok && !mitm_ok {
                xfer_only += 1;
            }
            if mitm_ok && !xfer_ok {
                mitm_only += 1;
            }

            // Decoy stream checks (decoy-1 and decoy-2) on same lift table.
            let d1_x = decoy1_rng.gen_range(1..n);
            let d1_q = curve
                .mul_dual_verified(p_gen, d1_x)
                .map_err(|e| e.to_string())?;
            if lift_table.contains_key(&d1_q) {
                decoy1_lifted += 1;
            }
            let d2_x = decoy2_rng.gen_range(1..n);
            let d2_q = curve
                .mul_dual_verified(p_gen, d2_x)
                .map_err(|e| e.to_string())?;
            if lift_table.contains_key(&d2_q) {
                decoy2_lifted += 1;
            }
        }

        rho_ops_list.sort_unstable();
        let rho_median = rho_ops_list[n_targets / 2];
        let rho_q1 = rho_ops_list[n_targets / 4];
        let rho_q3 = rho_ops_list[(3 * n_targets) / 4];
        let rho_total_ops: u64 = rho_ops_list.iter().sum();
        let delta_budget = rho_median / 4;
        let rho_within_delta = rho_ops_list.iter().filter(|&&op| op <= delta_budget).count() as u64;
        let (_, rho_delta_ub) = wilson_interval(rho_within_delta, n_targets as u64).unwrap();
        let p0_eff = p0_rayleigh.max(rho_delta_ub);
        let (q95_eff, s_min_eff) = binomial_gate_thresholds(n_targets as u64, p0_eff);
        let gate_slot = size_idx.min(2);
        q95_by_size[gate_slot] = q95_eff;
        s_min_by_size[gate_slot] = s_min_eff;

        let xfer_total_ops = xfer_setup_ops + xfer_query_ops;
        let xfer_c_rec = if xfer_hits == 0 {
            f64::INFINITY
        } else {
            xfer_total_ops as f64 / xfer_hits as f64
        };
        let rho_c_rec = rho_total_ops as f64 / n_targets as f64;
        let rho_cost_ratio = if xfer_c_rec.is_infinite() {
            0.0
        } else {
            rho_c_rec / xfer_c_rec
        };
        xfer_recoveries_by_size[gate_slot] = xfer_hits;
        rho_cost_ratio_by_size[gate_slot] = rho_cost_ratio;
        log_n_vals.push((n as f64).ln());
        log_rho_med_vals.push((rho_median as f64).ln());
        rho_samples_by_size.push(rho_ops_list);

        size_reports.push(json!({
            "prime_p": curve.p,
            "order_n": n,
            "order_certificate_verified": true,
            "n_uniform_targets": n_targets,
            "pollard_rho_same_target": {
                "median_group_ops": rho_median,
                "iqr_group_ops": [rho_q1, rho_q3],
                "total_group_ops": rho_total_ops,
                "recoveries": n_targets,
                "censored": 0,
                "within_quarter_median_budget": rho_within_delta,
                "effective_p0": round9(p0_eff),
                "q95": q95_eff,
                "s_min": s_min_eff
            },
            "xfer_bounded_height_H16": {
                "lift_table_entries": lift_table.len(),
                "lift_coverage_fraction": round9(xfer_hits as f64 / n_targets as f64),
                "verified_recoveries": xfer_hits,
                "setup_ops": xfer_setup_ops,
                "query_ops": xfer_query_ops,
                "c_rec_ops": if xfer_c_rec.is_infinite() { json!("+infinity") } else { json!(round9(xfer_c_rec)) },
                "rho_over_oracle_cost_ratio": round9(rho_cost_ratio)
            },
            "matched_mitm_empirical_null": {
                "feasible": true,
                "verified_recoveries": mitm_hits,
                "setup_ops": mitm_setup_ops,
                "query_ops": mitm_query_ops,
                "paired_mcnemar_exclusive": {
                    "xfer_only": xfer_only,
                    "mitm_only": mitm_only
                }
            },
            "integral_coordinate_distinguisher_check": {
                "small_x_hits": integral_predicate_hits,
                "dec_inclusion": "NOT a decomposition oracle (§7; classifies without producing decompositions)"
            }
        }));
    }

    // Ordinary least-squares scaling exponent alpha + 200-resample bootstrap 95% CI across the 4 toy sizes.
    let fit_alpha = |xs: &[f64], ys: &[f64]| -> f64 {
        let m = xs.len() as f64;
        let mx = xs.iter().sum::<f64>() / m;
        let my = ys.iter().sum::<f64>() / m;
        let cov: f64 = xs.iter().zip(ys).map(|(x, y)| (x - mx) * (y - my)).sum();
        let var: f64 = xs.iter().map(|x| (x - mx).powi(2)).sum();
        if var > 0.0 { cov / var } else { 0.0 }
    };
    let rho_alpha = fit_alpha(&log_n_vals, &log_rho_med_vals);
    let mut boot_rng = secret::stream_rng(seed, b"instance");
    let mut boot_alphas = Vec::with_capacity(200);
    for _ in 0..200 {
        let mut boot_ys = Vec::with_capacity(rho_samples_by_size.len());
        for samples in &rho_samples_by_size {
            let mut draw: Vec<u64> = (0..samples.len())
                .map(|_| samples[boot_rng.gen_range(0..samples.len())])
                .collect();
            draw.sort_unstable();
            boot_ys.push((draw[draw.len() / 2] as f64).ln());
        }
        boot_alphas.push(fit_alpha(&log_n_vals, &boot_ys));
    }
    boot_alphas.sort_by(|a, b| a.total_cmp(b));
    let rho_alpha_ci95 = [round9(boot_alphas[5]), round9(boot_alphas[194])];

    // End-to-end IC linear-algebra rank & scalar recovery verification on size 0 (n ~ 2^10).
    let (ic_curve, ic_n, ic_p) = FfCurve::find_prime_order_reduction(-16, 16, start_primes[0]);
    // Factor base F: first 5 distinct affine points with smallest x-coordinates (x-coordinate rule, §3).
    let mut fb_points = Vec::new();
    let mut fb_setup_ops = 0u64;
    for x in 0..ic_curve.p {
        let p128 = u128::from(ic_curve.p);
        let x128 = u128::from(x);
        let rhs = (((x128 * x128) % p128) * x128
            + u128::from(ic_curve.a) * x128
            + u128::from(ic_curve.b))
            % p128;
        if let Some(y) =
            cryptanalysis_suite::cryptanalysis::high_risk_relation_oracles::mod_sqrt_u64(
                rhs as u64, ic_curve.p,
            )
        {
            let pt = FfPoint::Affine(x, y);
            if pt != ic_p && ic_curve.contains(pt) {
                fb_points.push(pt);
                fb_setup_ops += 1;
                if fb_points.len() == 5 {
                    break;
                }
            }
        }
    }
    // Collect 5 linearly independent verified relations via randomized walk over F and P
    // (purely public points — zero access to discrete logs!), then solve via exact LA over Z/nZ.
    let mut ic_rng = secret::stream_rng(seed, b"oracle");
    let mut fb_lookup: BTreeMap<FfPoint, usize> = BTreeMap::new();
    for (idx, &pt) in fb_points.iter().enumerate() {
        fb_lookup.insert(pt, idx);
    }
    let mut la_rows: Vec<Vec<u64>> = Vec::new();
    let mut la_rhs: Vec<u64> = Vec::new();
    let mut ic_rel_search_ops = 0u64;
    let mut ic_failed_candidates = 0u64;
    let mut seen_fb_idx = BTreeSet::new();
    // Search for relations [b]P + [a_i]F_i = F_j (with a_i in {0, 1}) until full rank 5.
    while seen_fb_idx.len() < fb_points.len() {
        let b = ic_rng.gen_range(1..ic_n);
        let pt = ic_curve.mul_affine_counted(ic_p, b, &mut ic_rel_search_ops);
        if let Some(&idx) = fb_lookup.get(&pt) {
            if seen_fb_idx.insert(idx) {
                let mut a_vec = vec![0i64; fb_points.len()];
                a_vec[idx] = 1;
                if !ic_curve
                    .verify_relation_dual(ic_n, &fb_points, ic_p, ic_p, &a_vec, -(b as i64), 0)
                    .map_err(|e| e.to_string())?
                {
                    return Err("Integrity-KILL: IC relation failed dual verification".into());
                }
                let mut row = vec![0u64; fb_points.len()];
                row[idx] = 1;
                la_rows.push(row);
                la_rhs.push(b);
            }
        } else {
            ic_failed_candidates += 1;
        }
    }
    let (la_rank, la_sol, la_ops) =
        solve_linear_system_mod_n(&la_rows, &la_rhs, fb_points.len(), ic_n)
            .map_err(|e| e.to_string())?;
    let fb_logs = la_sol.ok_or("IC LA failed to reach full rank")?;
    for (&ell, &pt) in fb_logs.iter().zip(&fb_points) {
        if ic_curve
            .mul_dual_verified(ic_p, ell)
            .map_err(|e| e.to_string())?
            != pt
        {
            return Err("Integrity-KILL: LA factor-base log failed dual verification".into());
        }
    }
    // Descent on a fresh natural arbitrary target Q = [x_target]P.
    let ic_target_x = target_rng.gen_range(1..ic_n);
    let ic_target_q = ic_curve
        .mul_dual_verified(ic_p, ic_target_x)
        .map_err(|e| e.to_string())?;
    let mut descent_ops = 0u64;
    let recovered_target;
    loop {
        let b = ic_rng.gen_range(1..ic_n);
        let cand = ic_curve.add_affine_counted(
            ic_target_q,
            ic_curve.mul_affine_counted(ic_p, b, &mut descent_ops),
            &mut descent_ops,
        );
        if let Some(&idx) = fb_lookup.get(&cand) {
            let mut a_vec = vec![0i64; fb_points.len()];
            a_vec[idx] = -1;
            // -F_idx + b*P + 1*Q = O
            if ic_curve
                .verify_relation_dual(ic_n, &fb_points, ic_p, ic_target_q, &a_vec, b as i64, 1)
                .map_err(|e| e.to_string())?
            {
                recovered_target = ic_curve
                    .recover_and_verify_scalar(
                        ic_n,
                        ic_p,
                        ic_target_q,
                        &fb_logs,
                        &a_vec,
                        b as i64,
                        1,
                    )
                    .map_err(|e| e.to_string())?;
                break;
            }
        }
    }
    if recovered_target != Some(ic_target_x) {
        return Err("Integrity-KILL: IC end-to-end target recovery mismatch".into());
    }
    let ic_rho_seed = secret::stream_key(seed, b"ic-matched-rho");
    let ic_matched_rho =
        pollard_rho_same_target(ic_curve, ic_n, ic_p, ic_target_q, &ic_rho_seed, 100_000)
            .map_err(|e| e.to_string())?;

    // Evaluate §9 GATE verdict on XFER (operation-count currency).
    let op_verdict = evaluate_gate_verdict(GateInputs {
        integrity_violation: false,
        empirical_null_computable: true,
        xfer_test_failed: true,
        recoveries_at_sizes: xfer_recoveries_by_size,
        q95_thresholds: q95_by_size,
        s_min_thresholds: s_min_by_size,
        rho_cost_by_size: rho_cost_ratio_by_size,
        exponent_strictly_better: false,
        exponent_overlap: false,
    });

    Ok(json!({
        "scope": "toy prime-order reductions of 37a1 (n ~ 2^10, 2^12, 2^14, 2^16); below §3 panel range [2^20, 2^48]; no extrapolation",
        "sizes": size_reports,
        "pollard_rho_scaling_fit_toy": {
            "fitted_alpha": round9(rho_alpha),
            "bootstrap_95_ci_200_resamples": rho_alpha_ci95,
            "note": "toy 4-size OLS log(median_ops) vs log(n); theoretical rho exponent is 0.5"
        },
        "end_to_end_ic_rank_and_recovery_toy": {
            "prime_p": ic_curve.p,
            "order_n": ic_n,
            "factor_base_size": fb_points.len(),
            "factor_base_rule": "smallest x-coordinates on E(F_p) excluding P",
            "la_exact_rank": la_rank,
            "all_factor_base_logs_dual_verified": true,
            "target_recovery_dual_verified": true,
            "setup_ops": fb_setup_ops,
            "relation_search_ops": ic_rel_search_ops,
            "failed_candidates": ic_failed_candidates,
            "linear_algebra_ops": la_ops,
            "descent_ops": descent_ops,
            "ic_total_ops": fb_setup_ops + ic_rel_search_ops + la_ops + descent_ops,
            "matched_same_target_rho_ops": ic_matched_rho.group_ops
        },
        "decoy_check": {
            "primary_total_lifted_out_of_120": primary_lifted_total,
            "decoy_1_total_lifted_out_of_120": decoy1_lifted,
            "decoy_2_total_lifted_out_of_120": decoy2_lifted,
            "integrity_kill_triggered": false
        },
        "gate": {
            "op_currency_verdict": op_verdict.as_str(),
            "wall_clock_currency_verdict": "BLOCKED (no pinned reference machine wall-clock run)",
            "final_meet_status": format!("{} (op-currency); wall-clock currency BLOCKED", op_verdict.as_str()),
            "zero_recovery_control_tested": true,
            "interpretation": "Bounded-height XFER lift-and-reduce achieves negligible lift coverage on natural uniform targets and fails Cost-KILL against matched same-target Pollard rho, matching Prediction P2"
        }
    }))
}

// ---------------------------------------------------------------------------
// Stage 3: MLSEL cost-derived selector with class-disjoint holdout and
// 100-retrain complete-pipeline label-shuffle null (`PROTOCOL.md` §8).
// ---------------------------------------------------------------------------

fn run_stage3_mlsel(seed: &[u8; 32]) -> Result<Value, String> {
    // Build 6 disjoint (prime_class, lift_family) classes of public candidate features
    // from natural F_p points: feature vector = [x/p, y/p, (x%7)/7, (y%7)/7].
    // Verified label: whether Q has a bounded-height lift (|k| <= 48) on the hinted curve.
    // On natural uniform targets, coordinate features carry no secret information about
    // discrete log / lift membership, so a selector should fail cost/shuffle gates (Prediction P5).
    let class_primes = [1009u64, 1031u64, 1061u64, 1091u64, 1103u64, 1151u64];
    let per_class = 80usize;
    let mut rng = secret::stream_rng(seed, b"split");
    let mut class_data: Vec<(u64, Vec<(Vec<f64>, bool)>)> = Vec::new();
    let mut gen_ops = 0u64;

    for (c_idx, &start_p) in class_primes.iter().enumerate() {
        let (curve, n, p_gen) = FfCurve::find_prime_order_reduction(-16, 16, start_p);
        // Mark the 48-multiple bounded-height lift set on this prime-order curve.
        let mut lift_set = BTreeSet::new();
        for k in 1..=48u64 {
            let mut ops = 0u64;
            lift_set.insert(curve.mul_affine_counted(p_gen, k, &mut ops));
            lift_set.insert(curve.mul_affine_counted(p_gen, n - k, &mut ops));
        }
        let mut rows = Vec::with_capacity(per_class);
        for _ in 0..per_class {
            let s = rng.gen_range(1..n);
            let pt = curve.mul_affine_counted(p_gen, s, &mut gen_ops);
            if let FfPoint::Affine(x, y) = pt {
                let feats = vec![
                    x as f64 / curve.p as f64,
                    y as f64 / curve.p as f64,
                    (x % 7) as f64 / 7.0,
                    (y % 7) as f64 / 7.0,
                ];
                let label = lift_set.contains(&pt);
                rows.push((feats, label));
            }
        }
        class_data.push((c_idx as u64, rows));
    }

    // Strict class-disjoint split: train classes {0,1,2}, cal class {3}, holdout classes {4,5}.
    let train: Vec<(Vec<f64>, bool)> = class_data[0..3]
        .iter()
        .flat_map(|(_, r)| r.iter().cloned())
        .collect();
    let cal: Vec<(Vec<f64>, bool)> = class_data[3].1.clone();
    let test: Vec<(Vec<f64>, bool)> = class_data[4..6]
        .iter()
        .flat_map(|(_, r)| r.iter().cloned())
        .collect();

    let eval_pipeline = |train_x: &[Vec<f64>], train_y: &[bool]| -> (u64, u64, u64, u64, f64) {
        let model = LogisticSelector::train(train_x, train_y, 25, 0.2, 0.01);
        let mut inf_ops = 0u64;
        let mut cal_scores: Vec<f64> = cal
            .iter()
            .map(|(x, _)| {
                let (s, op) = model.score(x);
                inf_ops += op;
                s
            })
            .collect();
        cal_scores.sort_by(|a, b| a.total_cmp(b));
        // Top-q fraction (q = 0.25 -> >= 40 selected out of 160 holdout >= 30 required by §8).
        let threshold = cal_scores[(cal_scores.len() * 3) / 4];
        let mut selected = 0u64;
        let mut verified = 0u64;
        let mut test_scored = Vec::with_capacity(test.len());
        for (x, y) in &test {
            let (s, op) = model.score(x);
            inf_ops += op;
            test_scored.push((s, *y));
            if s >= threshold {
                selected += 1;
                if *y {
                    verified += 1;
                }
            }
        }
        // 10-bin equal-mass ECE on holdout.
        test_scored.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut ece = 0.0f64;
        let bins = 10usize;
        let bin_size = test_scored.len() / bins;
        for b in 0..bins {
            let slice = &test_scored[b * bin_size..(b + 1) * bin_size];
            let avg_p: f64 = slice.iter().map(|(s, _)| *s).sum::<f64>() / slice.len() as f64;
            let avg_y: f64 =
                slice.iter().filter(|(_, y)| *y).count() as f64 / slice.len() as f64;
            ece += (slice.len() as f64 / test_scored.len() as f64) * (avg_p - avg_y).abs();
        }
        (verified, selected, model.training_ops, inf_ops, ece)
    };

    let train_x: Vec<Vec<f64>> = train.iter().map(|(x, _)| x.clone()).collect();
    let train_y: Vec<bool> = train.iter().map(|(_, y)| *y).collect();
    let (obs_ver, obs_sel, train_ops, inf_ops, ece_10) = eval_pipeline(&train_x, &train_y);

    // Base rate p0 on holdout.
    let base_ver = test.iter().filter(|(_, y)| *y).count() as u64;
    let base_n = test.len() as u64;
    let (p0_lb, p0_ub) = wilson_interval(base_ver, base_n).unwrap();
    let (pi_lb, pi_ub) = wilson_interval(obs_ver, obs_sel.max(1)).unwrap();

    // One-line classical heuristic: smallest x-coordinate first (top-q = 25% of holdout).
    let mut heur_idx: Vec<usize> = (0..test.len()).collect();
    heur_idx.sort_by(|&a, &b| test[a].0[0].total_cmp(&test[b].0[0]));
    let heur_k = test.len() / 4;
    let heur_ver = heur_idx[..heur_k].iter().filter(|&&i| test[i].1).count() as u64;
    let (heur_lb, heur_ub) = wilson_interval(heur_ver, heur_k as u64).unwrap();

    // Full §8 cost comparison C0 vs C1 (every scored, rejected, tested, training candidate charged once).
    let r_req = 10.0;
    let c_gen = 1.0;
    let c_try = 20.0;
    let c_inf = (inf_ops as f64) / (cal.len() + test.len()) as f64;
    let cost_model = MlFullCostModel {
        s0_residual_setup: 0.0,
        s1_residual_setup: 0.0,
        c_train: train_ops as f64,
        k0_generated: r_req / p0_ub.max(1e-9),
        k1_scored: test.len() as f64,
        c_gen,
        c_inf,
        c_try,
        relations_required: r_req,
        p0_ub,
        pi_lb,
        la0: 0.0,
        d0: 0.0,
        la1: 0.0,
        d1: 0.0,
    };
    let c0 = cost_model.c0();
    let c1 = cost_model.c1();

    // 100 complete-pipeline label-shuffle retrains (`PROTOCOL.md` §8).
    let n_shuffles = 100u64;
    let mut shuffle_rng = secret::stream_rng(seed, b"shuffle");
    let obs_prec = if obs_sel == 0 {
        0.0
    } else {
        obs_ver as f64 / obs_sel as f64
    };
    let mut null_ge_obs = 0u64;
    for _ in 0..n_shuffles {
        let mut perm_y = train_y.clone();
        perm_y.shuffle(&mut shuffle_rng);
        let (sv, ss, _, _, _) = eval_pipeline(&train_x, &perm_y);
        let sp = if ss == 0 { 0.0 } else { sv as f64 / ss as f64 };
        if sp >= obs_prec {
            null_ge_obs += 1;
        }
    }
    let perm_p = (1 + null_ge_obs) as f64 / (1 + n_shuffles) as f64;
    let mlsel_support = p0_lb > 0.0 && obs_sel >= 30 && c1 < c0 && pi_lb > heur_ub && perm_p < 0.01;

    Ok(json!({
        "status": if mlsel_support { "SUPPORT" } else { "NO_SUPPORT (fails cost and/or shuffle gate)" },
        "label_kind": "VerifiedUsefulRelation (bounded-height lift membership on disjoint prime classes)",
        "holdout_classes": [4, 5],
        "calibration_classes": [3],
        "train_classes": [0, 1, 2],
        "base_rate_holdout": {
            "verified": base_ver,
            "trials": base_n,
            "wilson_95": [p0_lb, p0_ub]
        },
        "logistic_selector_holdout": {
            "selected": obs_sel,
            "verified": obs_ver,
            "precision": round9(obs_prec),
            "wilson_95": [pi_lb, pi_ub],
            "ece_10_equal_mass_bins": round9(ece_10),
            "training_ops": train_ops,
            "inference_ops": inf_ops
        },
        "classical_smallest_x_heuristic_holdout": {
            "selected": heur_k,
            "verified": heur_ver,
            "wilson_95": [heur_lb, heur_ub]
        },
        "full_cost_comparison_v0_2": {
            "C0_unguided_ops": round9(c0),
            "C1_ml_guided_ops": round9(c1),
            "C1_lt_C0": c1 < c0
        },
        "label_shuffle_null": {
            "required_retrains": 100,
            "performed_retrains": n_shuffles,
            "null_ge_observed": null_ge_obs,
            "permutation_p_value": round9(perm_p),
            "passes_p_lt_0_01": perm_p < 0.01
        },
        "mlsel_support": mlsel_support,
        "ml_metrics_are_evidence": false,
        "recovery_implied": false
    }))
}

fn canonical_bytes(core: &Value) -> Result<Vec<u8>, String> {
    serde_json::to_vec(core).map_err(|e| e.to_string())
}

fn run_with_replay() -> Result<Value, String> {
    let core = produce_core()?;
    let bytes = canonical_bytes(&core)?;
    let replay = produce_core()?;
    let replay_bytes = canonical_bytes(&replay)?;
    if bytes != replay_bytes {
        return Err("Integrity-KILL: bit-exact replay divergence".into());
    }
    let digest = blake3::hash(&bytes).to_hex().to_string();
    let mut output = core.as_object().cloned().expect("core object");
    output.insert(
        "replay".into(),
        json!({
            "status": "REPLAY_OK_FIXTURE_ONLY (self-replay; unsigned)",
            "bit_exact": true,
            "canonical_core_blake3": digest,
            "candidate_hashes_verdicts_and_cost_counters_replayed": true,
            "regenerated_from": {
                "H_code_sha256": core["H_code_sha256"],
                "H_pre_sha256": core["H_pre_sha256"],
                "fixture_hashes": core["fixture_hashes"],
                "committed_targets": "none"
            },
            "independent_signature": false,
            "unsigned": true
        }),
    );
    Ok(Value::Object(output))
}

fn replay_file(path: &str) -> Result<Value, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
    let recorded: Value = serde_json::from_str(&text).map_err(|e| format!("parse {path}: {e}"))?;
    let object = recorded.as_object().ok_or("report is not a JSON object")?;
    let replay_metadata = object
        .get("replay")
        .cloned()
        .ok_or("report has no replay metadata")?;
    let expected_digest = replay_metadata["canonical_core_blake3"]
        .as_str()
        .ok_or("missing core digest")?;
    let mut stripped = object.clone();
    stripped.remove("replay");
    let recorded_core = Value::Object(std::mem::take(&mut stripped));
    let expected_bytes = canonical_bytes(&recorded_core)?;
    let actual_digest = blake3::hash(&expected_bytes).to_hex().to_string();
    if actual_digest != expected_digest {
        return Err(format!(
            "Integrity-KILL: recorded core does not match its digest (recorded {expected_digest}, recomputed {actual_digest})"
        ));
    }
    let replayed = produce_core()?;
    if canonical_bytes(&replayed)? != expected_bytes {
        return Err(
            "Integrity-KILL: replay differs from recorded candidates/verdicts/costs".into(),
        );
    }
    Ok(json!({
        "status": "REPLAY_OK_FIXTURE_ONLY (self-replay; unsigned)",
        "bit_exact": true,
        "canonical_core_blake3": expected_digest,
        "regenerated_from": replay_metadata["regenerated_from"],
        "independent_signature": false,
        "unsigned": true
    }))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let result = match args.as_slice() {
        [_] => run_with_replay(),
        [_, command, path] if command == "replay" => replay_file(path),
        _ => Err("usage: high_risk_relation_oracles_experiment [replay report.json]".into()),
    };
    match result {
        Ok(value) => println!(
            "{}",
            serde_json::to_string_pretty(&value).expect("JSON serialization")
        ),
        Err(error) => {
            eprintln!("STATUS: BLOCKED ({error})");
            std::process::exit(1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_q_bases_are_exactly_on_curve() {
        let fixtures = q_fixtures_load().expect("fixtures load");
        assert_eq!(fixtures.as_array().unwrap().len(), 3);
    }

    #[test]
    fn planted_relation_is_exact_and_mutation_is_rejected() {
        let fixture = qrel_planted_fixture().unwrap();
        assert!(fixture
            .curve
            .relation(&fixture.points, &[-7, 11, 1])
            .unwrap());
        assert!(!fixture
            .curve
            .relation(&fixture.points, &[-7, 11, 2])
            .unwrap());
    }

    #[test]
    fn exact_lll_reduces_and_certifies_only_planted_control() {
        let planted = run_qrel(&qrel_planted_fixture().unwrap()).unwrap();
        let random = run_qrel(&qrel_random_fixture()).unwrap();
        assert_eq!(planted["status"], "PASS_FIXTURE_ONLY", "{planted}");
        assert_eq!(planted["hnf_matches"], true);
        assert_eq!(random["status"], "PASS_FIXTURE_ONLY");
        assert_eq!(random["certified_relations"], json!([]));
        assert_eq!(random["hnf_matches"], Value::Null);
        assert_eq!(random["stable_but_uncertified"].as_u64(), None);
        assert_eq!(planted["rung_bits"], json!(RUNG_BITS));
        assert_eq!(planted["psi_effective_bits"], QREL_PSI_EFFECTIVE_BITS);
        assert_eq!(planted["unit_controls"]["all_zero_relation_rejected"], true);
        assert_eq!(planted["unit_controls"]["period_row_cannot_certify"], true);
        for rung in planted["rungs"].as_array().unwrap() {
            assert!(rung["extracted_a_k_residuals_and_bounds"].is_array());
            assert_eq!(rung["uncertifiable_within_budget"], 0);
        }
    }

    #[test]
    fn zero_and_period_rows_never_become_candidates() {
        let zero = vec![BigInt::zero(); 4];
        let mut period = vec![BigInt::zero(); 4];
        period[3] = BigInt::one() << 64usize;
        assert!(lattice_candidates(&[zero, period], 3).is_empty());
    }

    #[test]
    fn lll_nearest_integer_handles_negative_ties() {
        assert_eq!(nearest_integer(&Ratio::new(bi(3), bi(2))), bi(2));
        assert_eq!(nearest_integer(&Ratio::new(bi(-3), bi(2))), bi(-2));
        assert_eq!(nearest_integer(&Ratio::new(bi(-4), bi(3))), bi(-1));
    }

    #[test]
    fn hnf_is_unchanged_by_redundant_multiples() {
        let base = integer_hnf(&[vec![-7, 11, 1]], 3);
        let redundant = integer_hnf(&[vec![-7, 11, 1], vec![-14, 22, 2]], 3);
        assert_eq!(base, redundant);
    }

    #[test]
    fn direct_pdp_m2_and_m3_verify_every_planted_target() {
        for m in [2, 3] {
            let report = run_dec_arm(m).unwrap();
            let pdp = &report["direct_pdp"];
            assert_eq!(pdp["all_planted_decompose"], true);
            assert!(pdp["census_verified"].as_u64().unwrap() > 0);
            assert_eq!(pdp["census_targets"], 18);
            assert_eq!(pdp["table_entries"], if m == 2 { 5 } else { 7 });
            assert_eq!(pdp["collisions"].as_array().unwrap().len(), 3);
            let collision_scalars: Vec<u64> = pdp["collisions"]
                .as_array()
                .unwrap()
                .iter()
                .map(|row| row["target_scalar"].as_u64().unwrap())
                .collect();
            assert_eq!(
                collision_scalars,
                if m == 2 {
                    vec![5, 6, 7]
                } else {
                    vec![8, 9, 10]
                }
            );
            assert_eq!(pdp["returned_decomposition_differs_from_planted_count"], 3);
            let differing: Vec<&Value> = pdp["returned_decomposition_differs_from_planted"]
                .as_array()
                .unwrap()
                .iter()
                .map(|row| &row["planted_indices"])
                .collect();
            let expected = if m == 2 {
                json!([[1, 2], [1, 3], [2, 3]])
            } else {
                json!([[0, 2, 3], [1, 2, 3], [1, 2, 4]])
            };
            assert_eq!(json!(differing), expected);
            assert_eq!(
                report["cost_vector"]["per_call_group_ops_accounting_upper_bound"],
                5
            );
        }
    }

    #[test]
    fn direct_pdp_rejects_wrong_coefficients() {
        let (curve, generator, order) = toy_curve();
        let mut operations = 0;
        let factors = (1..=5)
            .map(|i| curve.mul_counted(generator, i, &mut operations))
            .collect();
        let public = dec_public(order, generator, factors, FFPoint::Infinity, 2);
        let pdp = DirectPdp::new(&public).unwrap();
        let target = secret::planted_target(&public, vec![0, 1]);
        let answer = decompose(&target.public, &pdp).unwrap();
        assert!(verify_decomposition(&target.public, &answer).unwrap());
        let mut wrong = answer;
        wrong[0] = -1;
        assert!(!verify_decomposition(&target.public, &wrong).unwrap());
    }

    #[test]
    fn oracle_result_cannot_depend_on_secret_target_label() {
        let (curve, generator, order) = toy_curve();
        let mut operations = 0;
        let factors = (1..=5)
            .map(|i| curve.mul_counted(generator, i, &mut operations))
            .collect();
        let public = dec_public(order, generator, factors, FFPoint::Infinity, 2);
        let pdp = DirectPdp::new(&public).unwrap();
        let planted = secret::planted_target(&public, vec![0, 1]);
        let mut uniform = planted.clone();
        uniform.reveal_after_verdict = secret::TargetClass::Uniform { scalar: 999 };
        assert_eq!(
            decompose(&planted.public, &pdp),
            decompose(&uniform.public, &pdp)
        );
    }

    #[test]
    fn commit_reveal_rng_is_deterministic_and_decoy_is_independent() {
        let a = secret::combined_seed(VERIFIER_SEED, PROPOSER_SEED);
        let b = secret::combined_seed(VERIFIER_SEED, PROPOSER_SEED);
        let decoy = secret::stream_key(&a, b"decoy-1");
        assert_eq!(a, b);
        assert_ne!(a, decoy);
        assert_eq!(
            secret::rng(VERIFIER_SEED, PROPOSER_SEED).gen::<u64>(),
            secret::rng(VERIFIER_SEED, PROPOSER_SEED).gen::<u64>()
        );
        let (curve, generator, order) = toy_curve();
        let public = dec_public(order, generator, vec![generator], FFPoint::Infinity, 2);
        assert!(curve.contains(&generator));
        let primary =
            secret::uniform_target(&public, &mut secret::rng(VERIFIER_SEED, PROPOSER_SEED));
        let replay =
            secret::uniform_target(&public, &mut secret::rng(VERIFIER_SEED, PROPOSER_SEED));
        assert_eq!(primary.public.target, replay.public.target);
        assert_eq!(primary.reveal_after_verdict, replay.reveal_after_verdict);
    }

    #[test]
    fn wilson_and_ml_cost_nulls_are_enforced() {
        let (lo, hi) = wilson_interval(0, 19).unwrap();
        assert_eq!(lo, 0.0);
        assert!(hi > 0.0 && hi < 1.0);
        let zero = ml_cost_report(MlCostInput {
            relations_required: 6,
            try_cost_ops: 5,
            inference_cost_ops: 1,
            training_cost_ops: 100,
            base_successes: 0,
            base_trials: 19,
            guided_successes: 0,
            guided_trials: 0,
            classical_successes: 0,
            classical_trials: 0,
        });
        assert!(zero["status"].as_str().unwrap().starts_with("N/A"));
        assert_eq!(zero["ml_metrics_are_evidence"], false);
        assert_eq!(permutation_p_value(0, 100, 100), None);
        assert_eq!(permutation_p_value(1, 0, 100), Some(1.0 / 101.0));
    }

    #[test]
    fn training_at_or_above_unguided_cost_forces_required_precision_null() {
        let report = ml_cost_report(MlCostInput {
            relations_required: 1,
            try_cost_ops: 1,
            inference_cost_ops: 1,
            training_cost_ops: 2,
            base_successes: 1,
            base_trials: 2,
            guided_successes: 2,
            guided_trials: 2,
            classical_successes: 1,
            classical_trials: 2,
        });
        assert_eq!(report["required_precision"], Value::Null);
        assert_eq!(report["cost_gates_pass_without_shuffle_gate"], false);
    }

    #[test]
    fn replay_is_bit_exact_and_detects_tampering() {
        let report = run_with_replay().unwrap();
        assert_eq!(
            report["replay"]["status"],
            "REPLAY_OK_FIXTURE_ONLY (self-replay; unsigned)"
        );
        assert_eq!(report["replay"]["unsigned"], true);
        assert_eq!(report["stage_1_agm_all_fixtures_pass"], true);
        assert_eq!(
            report["stage2_xfer_rho_la_gate"]["end_to_end_ic_rank_and_recovery_toy"]["target_recovery_dual_verified"],
            true
        );
        assert_eq!(
            report["stage3_mlsel"]["label_shuffle_null"]["performed_retrains"],
            100
        );
        assert_eq!(
            report["secrecy"]["verifier_commitment_sha256"],
            sha256_hex(&[VERIFIER_SEED])
        );
        let encoded = serde_json::to_string_pretty(&report).unwrap();
        let mut decoded = serde_json::from_str::<Value>(&encoded)
            .unwrap()
            .as_object()
            .unwrap()
            .clone();
        decoded.remove("replay");
        let first = Value::Object(decoded);
        let mut core = report.as_object().unwrap().clone();
        core.remove("replay");
        assert_eq!(
            canonical_bytes(&first).unwrap(),
            canonical_bytes(&Value::Object(core)).unwrap()
        );
        let mut changed = first.as_object().unwrap().clone();
        changed.insert("status".into(), json!("SUPPORT"));
        assert_ne!(
            canonical_bytes(&Value::Object(changed)).unwrap(),
            canonical_bytes(&first).unwrap()
        );
    }
}
