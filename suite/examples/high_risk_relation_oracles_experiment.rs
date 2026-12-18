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

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::Ratio;
use num_traits::{One, Signed, ToPrimitive, Zero};
use rand::seq::SliceRandom;
#[cfg(test)]
use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha20Rng;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, BTreeSet};
use std::fs;

const A_MAX: i64 = 1 << 20;
const RUNG_BITS: [u32; 7] = [64, 128, 192, 256, 512, 1024, 4096];
const VERIFIER_SEED: &[u8] = b"high-risk-relation-oracles/verifier/v1";
const PROPOSER_SEED: &[u8] = b"high-risk-relation-oracles/proposer/v1";
const DECOY_VERIFIER_SEED: &[u8] = b"high-risk-relation-oracles/decoy-verifier/v1";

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

fn q_fixtures_load() -> Result<Value, String> {
    let fixtures = [
        (curve_37a1(), vec![qp(0, 0)]),
        (curve_389a1(), vec![qp(-1, 1), qp(0, 0)]),
        (curve_5077a1(), vec![qp(-2, 3), qp(-1, 3), qp(0, 2)]),
    ];
    let mut rows = Vec::new();
    for (curve, basis) in fixtures {
        if basis.iter().any(|p| !curve.contains(p)) {
            return Err(format!("{} basis point is off curve", curve.label));
        }
        rows.push(json!({
            "label": curve.label,
            "basis_points_exactly_on_curve": true,
            "rank": curve.external_rank,
            "rank_and_basis_provenance": "external-table fact; not recomputed here"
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
    residual: BigInt,
}

fn lattice_candidates(basis: &[Vec<BigInt>], points: usize) -> Vec<Candidate> {
    let mut unique: BTreeMap<Vec<i64>, BigInt> = BTreeMap::new();
    for row in basis {
        let coefficients: Option<Vec<i64>> = row[..points]
            .iter()
            .map(|x| x.to_i64().filter(|v| v.abs() <= A_MAX))
            .collect();
        let Some(coefficients) = coefficients else {
            continue;
        };
        if coefficients.iter().all(|&x| x == 0) {
            continue;
        }
        let coefficients = canonical_relation(coefficients);
        let residual = row[points].abs();
        unique
            .entry(coefficients)
            .and_modify(|old| *old = (*old).clone().min(residual.clone()))
            .or_insert(residual);
    }
    unique
        .into_iter()
        .map(|(coefficients, residual)| Candidate {
            coefficients,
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
    let mut history: BTreeMap<Vec<i64>, Vec<(usize, BigInt)>> = BTreeMap::new();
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
        for candidate in candidates {
            let entries = history.entry(candidate.coefficients.clone()).or_default();
            entries.push((rung, candidate.residual));
            let stable = entries.len() >= 3 && {
                let n = entries.len();
                entries[n - 3].0 + 2 == rung
                    && entries[n - 2].0 + 1 == rung
                    && entries[n - 1].0 == rung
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
            "candidates": history.values().filter(|v| v.last().is_some_and(|x| x.0 == rung)).count(),
            "ladder_stable": stable_now,
            "certified_stabling_events": certified_now,
            "certified_unique_so_far": certified.len(),
            "stable_but_uncertified": stable_uncertified_now,
            "stable_but_uncertified_vectors": stable_uncertified_vectors,
            "failed_candidates": failed_now,
            "lll_swaps": swaps
        }));
    }

    let discovered: Vec<Vec<i64>> = certified.iter().cloned().collect();
    let discovered_hnf = integer_hnf(&discovered, width);
    let hnf_matches = fixture
        .planted_hnf
        .as_ref()
        .is_none_or(|h| h == &discovered_hnf);
    let random_clean = fixture.planted_hnf.is_some() || discovered.is_empty();
    let pass = hnf_matches
        && random_clean
        && fixture
            .planted_hnf
            .as_ref()
            .is_none_or(|_| !discovered.is_empty());
    Ok(json!({
        "name": fixture.name,
        "approximate_data_status": "supplied rational fixture; not computed canonical heights or elliptic logs",
        "lll_arithmetic": "BigInt basis and BigRational Gram-Schmidt; delta=99/100",
        "a_max": A_MAX,
        "rungs": rungs,
        "certified_relations": discovered,
        "certified_hnf": discovered_hnf,
        "planted_hnf": fixture.planted_hnf,
        "hnf_matches": hnf_matches,
        "random_control_zero_certified": random_clean,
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
    }))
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
    table: BTreeMap<FFPoint, Vec<i64>>,
    setup_group_ops: u64,
    per_query_group_ops: u64,
}

impl DirectPdp {
    fn new(public: &PublicInstance) -> Result<Self, String> {
        if public.summands != 2 && public.summands != 3 {
            return Err("direct PDP fixture supports m=2 and m=3".into());
        }
        let f = public.factor_base.len();
        let mut table = BTreeMap::<FFPoint, Vec<i64>>::new();
        let mut operations = 0u64;
        if public.order == 0
            || !public.curve.contains(&public.generator)
            || !public.curve.contains(&public.target)
            || public.factor_base.iter().any(|p| !public.curve.contains(p))
            || public
                .curve
                .mul_counted(public.generator, public.order, &mut operations)
                != FFPoint::Infinity
        {
            return Err("invalid public finite-field instance".into());
        }
        for i in 0..f {
            for j in i + 1..f {
                if public.summands == 2 {
                    let sum = public.curve.add_counted(
                        public.factor_base[i],
                        public.factor_base[j],
                        &mut operations,
                    );
                    let mut coefficients = vec![0i64; f];
                    coefficients[i] = 1;
                    coefficients[j] = 1;
                    table.entry(sum).or_insert(coefficients);
                } else {
                    for k in j + 1..f {
                        let pair = public.curve.add_counted(
                            public.factor_base[i],
                            public.factor_base[j],
                            &mut operations,
                        );
                        let sum =
                            public
                                .curve
                                .add_counted(pair, public.factor_base[k], &mut operations);
                        let mut coefficients = vec![0i64; f];
                        coefficients[i] = 1;
                        coefficients[j] = 1;
                        coefficients[k] = 1;
                        table.entry(sum).or_insert(coefficients);
                    }
                }
            }
        }
        let per_query_group_ops = if public.summands == 2 {
            f as u64
        } else {
            (f * f) as u64
        };
        Ok(Self {
            table,
            setup_group_ops: operations,
            per_query_group_ops,
        })
    }
}

/// The only oracle entry point.  Its type makes privileged target handling
/// impossible inside this module: no secret or label-correlated metadata is
/// accepted, and ordering plays no role in table lookup.
fn decompose(public: &PublicInstance, pdp: &DirectPdp) -> Option<Vec<i64>> {
    pdp.table.get(&public.target).cloned()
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

    pub fn rng(verifier: &[u8], proposer: &[u8]) -> ChaCha20Rng {
        ChaCha20Rng::from_seed(combined_seed(verifier, proposer))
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
    Some(((center - radius).max(0.0), upper))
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
            "verified": verified,
            "target_generation_group_ops": target.generation_group_ops,
            "candidate_group_ops_including_failure": pdp.per_query_group_ops,
            "revealed_after_verdict": match &target.reveal_after_verdict {
                secret::TargetClass::Planted { indices } => json!({"class":"planted","indices":indices}),
                secret::TargetClass::Uniform { scalar } => json!({"class":"uniform","scalar":scalar}),
            }
        }));
    }
    Ok((successes, events))
}

fn run_dec_arm(summands: usize) -> Result<Value, String> {
    let (curve, generator, order) = toy_curve();
    let mut setup_ops = 0;
    let factor_base: Vec<FFPoint> = (1..=5)
        .map(|i| curve.mul_counted(generator, i, &mut setup_ops))
        .collect();
    let template = dec_public(order, generator, factor_base, FFPoint::Infinity, summands);
    let pdp = DirectPdp::new(&template)?;

    // Exhaustive uniform-in-G targets give an empirical null, not a sampled
    // substitute.  The scalar remains in secret::Target until after evaluation.
    let mut uniform = Vec::new();
    for scalar in 0..order {
        let mut operations = 0;
        let target = curve.mul_counted(generator, scalar, &mut operations);
        let mut public = template.clone();
        public.target = target;
        uniform.push(secret::Target {
            public,
            generation_group_ops: operations,
            reveal_after_verdict: secret::TargetClass::Uniform { scalar },
        });
    }
    // ChaCha20 fixes the replay order without changing the exhaustive target
    // set or exposing the scalar/class to the oracle.
    uniform.shuffle(&mut secret::rng(VERIFIER_SEED, PROPOSER_SEED));
    let (uniform_successes, uniform_events) = evaluate_targets(&uniform, &pdp)?;

    let f = template.factor_base.len();
    let mut planted = Vec::new();
    for i in 0..f {
        for j in i + 1..f {
            if summands == 2 {
                planted.push(secret::planted_target(&template, vec![i, j]));
            } else {
                for k in j + 1..f {
                    planted.push(secret::planted_target(&template, vec![i, j, k]));
                }
            }
        }
    }
    let (planted_successes, planted_events) = evaluate_targets(&planted, &pdp)?;
    let target_generation_ops: u64 = uniform
        .iter()
        .chain(&planted)
        .map(|target| target.generation_group_ops)
        .sum();
    let (uniform_lb, uniform_ub) =
        wilson_interval(uniform_successes, order).expect("nonempty targets");
    let (planted_lb, planted_ub) =
        wilson_interval(planted_successes, planted.len() as u64).expect("planted targets");
    let unique_represented = pdp.table.len() as u64;
    let combinations = if summands == 2 {
        f * (f - 1) / 2
    } else {
        f * (f - 1) * (f - 2) / 6
    } as u64;
    let row_weight = summands as u64 + 1;
    Ok(json!({
        "curve": "y^2=x^3+2x+2/F17; exact enumeration gives prime #E=19",
        "factor_base_size": f,
        "summands": summands,
        "direct_pdp": {
            "table_entries": pdp.table.len(),
            "uniform_targets": order,
            "uniform_verified": uniform_successes,
            "uniform_rate": uniform_successes as f64 / order as f64,
            "uniform_wilson_95": [uniform_lb, uniform_ub],
            "planted_targets": planted.len(),
            "planted_verified": planted_successes,
            "planted_wilson_95": [planted_lb, planted_ub],
            "empirical_unique_decomposition_fraction": unique_represented as f64 / order as f64,
            "analytic_distinct_summand_heuristic": combinations as f64 / order as f64,
            "all_planted_decompose": planted_successes as usize == planted.len(),
            "events": uniform_events.into_iter().chain(planted_events).collect::<Vec<_>>()
        },
        "cost_vector": {
            "setup_group_ops_including_factor_base_and_target_generation": pdp.setup_group_ops + setup_ops + target_generation_ops,
            "failed_candidates": order - uniform_successes,
            "per_call_group_ops_accounting_upper_bound": pdp.per_query_group_ops,
            "algorithmic_table_bytes": pdp.table.len() * (2 * std::mem::size_of::<u64>() + f * std::mem::size_of::<i64>()),
            "linear_algebra_lower_bound_w_f_squared": row_weight * (f * f) as u64,
            "linear_algebra_measured": null,
            "linear_algebra_status": "BLOCKED: no sparse LA benchmark requested",
            "descent_group_ops_per_verified_target": summands.saturating_sub(1),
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
            "status": "N/A: nothing to select (p_0 is zero or unmeasurable)",
            "base_rate": if input.base_trials == 0 { None } else { Some(0.0) },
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
    let planted = run_qrel(&qrel_planted_fixture()?)?;
    let random = run_qrel(&qrel_random_fixture())?;
    let qrel_pass =
        planted["status"] == "PASS_FIXTURE_ONLY" && random["status"] == "PASS_FIXTURE_ONLY";
    let verifier_commitment = sha256_hex(&[VERIFIER_SEED]);
    let proposer_commitment = sha256_hex(&[PROPOSER_SEED]);
    let seed = secret::combined_seed(VERIFIER_SEED, PROPOSER_SEED);
    let decoy_seed = secret::combined_seed(DECOY_VERIFIER_SEED, PROPOSER_SEED);
    let h_pre = sha256_hex(&[include_bytes!(
        "../../research/high_risk_relation_oracles_20261218/PROTOCOL_DRAFT.md"
    )]);
    let h_code = sha256_hex(&[include_bytes!("high_risk_relation_oracles_experiment.rs")]);
    let ml = ml_cost_report(MlCostInput {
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
    Ok(json!({
        "schema": "high-risk-relation-oracles-fixture/v1",
        "standing": "pcc:unverified; producer self-check, not an independent execution verdict",
        "status": "BLOCKED",
        "blocked": [
            "real canonical heights and elliptic logarithms: only supplied approximate QREL fixture data are consumed",
            "XFER: no lift-and-reduce experiment is implemented",
            "full recovery, same-target rho, scaling/bootstrap, binomial and end-to-end statistical gates"
        ],
        "H_pre_sha256": h_pre,
        "H_code_sha256": h_code,
        "secrecy": {
            "rng": "ChaCha20Rng from SHA256(verifier_seed || proposer_seed)",
            "verifier_commitment_sha256": verifier_commitment,
            "proposer_commitment_sha256": proposer_commitment,
            "combined_seed_revealed_after_verdict": hex::encode(seed),
            "decoy_independent_seed_revealed_after_verdict": hex::encode(decoy_seed),
            "public_instance_contains_secret": false,
            "oracle_accepts_target_class_or_seed": false,
            "decoy_and_planted_blind_statistical_comparison": "BLOCKED with full statistical gates"
        },
        "q_instances": q_fixtures_load()?,
        "qrel": {
            "panel_status": if qrel_pass { "PASS_FIXTURE_ONLY" } else { "INTEGRITY_KILL" },
            "planted": planted,
            "random_matched": random,
            "real_height_cross_check": "BLOCKED: canonical heights are not computed",
            "security_claim": false
        },
        "dec": {
            "m2": run_dec_arm(2)?,
            "m3": run_dec_arm(3)?
        },
        "mlsel": ml,
        "xfer": {"status": "BLOCKED", "recoveries": 0},
        "full_gates": {
            "status": "BLOCKED",
            "rho_ran": false,
            "recovery_ran": false,
            "sparse_LA_ran": false,
            "statistical_gates_ran": false
        }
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
            "bit_exact": true,
            "canonical_core_blake3": digest,
            "candidate_hashes_verdicts_and_cost_counters_replayed": true,
            "independent_signature": false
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
        "status": "REPLAY_OK_FIXTURE_ONLY",
        "bit_exact": true,
        "canonical_core_blake3": expected_digest,
        "independent_signature": false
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
        assert_eq!(random["stable_but_uncertified"].as_u64(), None);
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
            assert!(pdp["uniform_verified"].as_u64().unwrap() > 0);
            assert_eq!(pdp["uniform_targets"], 19);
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
        let decoy = secret::combined_seed(DECOY_VERIFIER_SEED, PROPOSER_SEED);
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
