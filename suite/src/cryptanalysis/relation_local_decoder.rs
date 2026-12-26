//! Local correction/list recovery for the relation word `chi(a + b*d)`.
//!
//! The candidate uses five base-line queries, one target-line query, quadratic
//! interpolation and algebraic roots. Full enumeration exists only in the
//! separate direct-join reference and in test-only ground truth.

use std::collections::{BTreeSet, HashMap};
use std::fs::OpenOptions;
use std::io::Write;
use std::path::PathBuf;

use clap::Args;
use num_bigint::BigUint;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

use crate::ecc::curve::CurveParams;
use crate::ecc::point::Point;

pub const PROTOCOL_SHA256: &str =
    "37043f73d06ef0ed3c09b4ac95f191b80897b8eefd708acac3d7a8e5edce3460";
pub const SEEDS_SHA256: &str = "117b6549bced15699556a5d637b0e2bf26dddfe62460525b9a219a13349d7096";
pub const PROTOCOL_V2_SHA256: &str =
    "b3b46a7af3581110e7590c3f3f4012079c82440f721a3ee3bc3074d6afa58601";
pub const SEEDS_V2_SHA256: &str =
    "73e204ffcddb024b4dff3ef339ff48dae342feec0f64b58081ed1ecd6d34a283";
const STUDY_ID: &str = "RLD-20261223-v1";
const EVIDENCE_STUDY_ID: &str = "RLD-20261223-v2";
const DIAGNOSTIC_P: [u64; 6] = [3, 5, 7, 11, 19, 31];
const ESCALATION_P: [u64; 3] = [47, 71, 107];
const SYNTHETIC_R: [u64; 4] = [17, 31, 61, 127];
const REPLICATES: [u64; 3] = [0, 1, 2];

#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Cost {
    pub queries: u64,
    pub scalar_muls: u64,
    pub group_adds: u64,
    pub field_adds: u64,
    pub field_muls: u64,
    pub inversions: u64,
    pub exponentiations: u64,
    pub exponent_muls: u64,
    pub exponent_squarings: u64,
    pub root_calls: u64,
    pub list_operations: u64,
}

impl Cost {
    pub fn total_units(&self) -> u64 {
        64 * (self.queries + self.scalar_muls)
            + self.group_adds
            + self.field_adds
            + 2 * self.field_muls
            + 16 * self.inversions
            + 8 * self.exponentiations
            + 2 * self.exponent_muls
            + self.exponent_squarings
            + self.root_calls
            + self.list_operations
    }

    pub fn add_assign(&mut self, other: &Cost) {
        self.queries += other.queries;
        self.scalar_muls += other.scalar_muls;
        self.group_adds += other.group_adds;
        self.field_adds += other.field_adds;
        self.field_muls += other.field_muls;
        self.inversions += other.inversions;
        self.exponentiations += other.exponentiations;
        self.exponent_muls += other.exponent_muls;
        self.exponent_squarings += other.exponent_squarings;
        self.root_calls += other.root_calls;
        self.list_operations += other.list_operations;
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PublicPoint {
    pub x: u64,
    pub y: u64,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ToyInstance {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub g: PublicPoint,
}

impl ToyInstance {
    fn curve_params(&self) -> CurveParams {
        CurveParams {
            name: "RLD-public-toy",
            p: BigUint::from(self.p),
            a: BigUint::from(self.a),
            b: BigUint::from(self.b),
            gx: BigUint::from(self.g.x),
            gy: BigUint::from(self.g.y),
            n: BigUint::from(self.r),
            h: 1,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct QueryRecord {
    pub a: u64,
    pub b: u64,
    pub symbol: u64,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct EvidenceIdentity {
    pub schema: String,
    pub study_id: String,
    pub source_revision: String,
    pub protocol_sha256: String,
    pub seeds_sha256: String,
    pub exact_command: String,
}

impl EvidenceIdentity {
    fn test() -> Self {
        Self {
            schema: "rld.evidence-identity/v2".into(),
            study_id: EVIDENCE_STUDY_ID.into(),
            source_revision: "0000000000000000000000000000000000000001".into(),
            protocol_sha256: PROTOCOL_V2_SHA256.into(),
            seeds_sha256: SEEDS_V2_SHA256.into(),
            exact_command: "library test fixture".into(),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct SyntheticFixture {
    pub modulus: u64,
    pub target_symbol: u64,
    pub polynomial: Vec<u64>,
    pub scalar: u64,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ReplayCertificate {
    pub schema: String,
    pub identity: EvidenceIdentity,
    pub case_id: String,
    pub arm: String,
    pub replicate: u64,
    pub instance: Option<ToyInstance>,
    pub target: Option<PublicPoint>,
    pub response_target: Option<PublicPoint>,
    pub polynomial: Option<Vec<u64>>,
    pub transcript: Vec<QueryRecord>,
    pub roots_at_target: Vec<u64>,
    pub roots_shifted: Vec<u64>,
    pub scalar: Option<u64>,
    pub reason: String,
    pub charged: Cost,
    pub charged_units: u64,
    pub fixture_scalar_muls: u64,
    pub permutation: Option<Vec<u64>>,
    pub enumeration: Option<Vec<u64>>,
    pub synthetic: Option<SyntheticFixture>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Gate {
    pub exact: bool,
    pub queries_below_r: bool,
    pub scalar_muls_below_r: bool,
    pub units_below_direct_join: bool,
    pub no_candidate_enumeration: bool,
    pub below_gate: bool,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ExperimentRow {
    pub schema: String,
    pub study_id: String,
    pub identity: EvidenceIdentity,
    pub case_id: String,
    pub arm: String,
    pub replicate: u64,
    pub instance: Option<ToyInstance>,
    pub target: Option<PublicPoint>,
    pub status: String,
    pub exact: bool,
    pub polynomial: Option<Vec<u64>>,
    pub transcript: Vec<QueryRecord>,
    pub roots_at_target: Vec<u64>,
    pub roots_shifted: Vec<u64>,
    pub scalar: Option<u64>,
    pub cost: Cost,
    pub total_units: u64,
    pub direct_join_units: Option<u64>,
    pub gate: Option<Gate>,
    pub certificate: Option<ReplayCertificate>,
    pub fixture_scalar_muls: u64,
    pub full_enumeration_reference: bool,
    #[serde(skip_serializing, skip_deserializing)]
    response_target: Option<PublicPoint>,
    #[serde(skip_serializing, skip_deserializing)]
    permutation: Option<Vec<u64>>,
    #[serde(skip_serializing, skip_deserializing)]
    enumeration: Option<Vec<u64>>,
    #[serde(skip_serializing, skip_deserializing)]
    synthetic: Option<SyntheticFixture>,
}

impl ExperimentRow {
    fn new(case_id: String, arm: &str, replicate: u64) -> Self {
        Self {
            schema: "rld.experiment-row/v1".into(),
            study_id: STUDY_ID.into(),
            identity: EvidenceIdentity::test(),
            case_id,
            arm: arm.into(),
            replicate,
            instance: None,
            target: None,
            status: "not_run".into(),
            exact: false,
            polynomial: None,
            transcript: Vec::new(),
            roots_at_target: Vec::new(),
            roots_shifted: Vec::new(),
            scalar: None,
            cost: Cost::default(),
            total_units: 0,
            direct_join_units: None,
            gate: None,
            certificate: None,
            fixture_scalar_muls: 0,
            full_enumeration_reference: false,
            response_target: None,
            permutation: None,
            enumeration: None,
            synthetic: None,
        }
    }

    fn set_identity(&mut self, identity: &EvidenceIdentity) {
        self.schema = "rld.experiment-row/v2".into();
        self.study_id = identity.study_id.clone();
        self.identity = identity.clone();
        if let Some(certificate) = &mut self.certificate {
            certificate.identity = identity.clone();
        }
    }

    fn finish(mut self) -> Self {
        self.total_units = self.cost.total_units();
        self.certificate = Some(ReplayCertificate {
            schema: "rld.replay-certificate/v2".into(),
            identity: self.identity.clone(),
            case_id: self.case_id.clone(),
            arm: self.arm.clone(),
            replicate: self.replicate,
            instance: self.instance.clone(),
            target: self.target,
            response_target: self.response_target,
            polynomial: self.polynomial.clone(),
            transcript: self.transcript.clone(),
            roots_at_target: self.roots_at_target.clone(),
            roots_shifted: self.roots_shifted.clone(),
            scalar: self.scalar,
            reason: self.status.clone(),
            charged: self.cost.clone(),
            charged_units: self.total_units,
            fixture_scalar_muls: self.fixture_scalar_muls,
            permutation: self.permutation.clone(),
            enumeration: self.enumeration.clone(),
            synthetic: self.synthetic.clone(),
        });
        self
    }
}

#[derive(Clone, Debug)]
struct Attempt {
    status: String,
    polynomial: Option<Vec<u64>>,
    transcript: Vec<QueryRecord>,
    roots_at_target: Vec<u64>,
    roots_shifted: Vec<u64>,
    candidates: Vec<u64>,
    cost: Cost,
}

fn add_mod(a: u64, b: u64, modulus: u64, cost: &mut Cost) -> u64 {
    cost.field_adds += 1;
    ((a as u128 + b as u128) % modulus as u128) as u64
}

fn sub_mod(a: u64, b: u64, modulus: u64, cost: &mut Cost) -> u64 {
    cost.field_adds += 1;
    ((a as u128 + modulus as u128 - b as u128) % modulus as u128) as u64
}

fn mul_mod(a: u64, b: u64, modulus: u64, cost: &mut Cost) -> u64 {
    cost.field_muls += 1;
    ((a as u128 * b as u128) % modulus as u128) as u64
}

fn inv_mod(value: u64, modulus: u64, cost: &mut Cost) -> Option<u64> {
    cost.inversions += 1;
    inv_raw(value, modulus)
}

fn pow_mod(mut base: u64, mut exponent: u64, modulus: u64, cost: &mut Cost) -> u64 {
    cost.exponentiations += 1;
    let mut out = 1;
    while exponent != 0 {
        if exponent & 1 == 1 {
            cost.exponent_muls += 1;
            out = ((out as u128 * base as u128) % modulus as u128) as u64;
        }
        exponent >>= 1;
        if exponent != 0 {
            cost.exponent_squarings += 1;
            base = ((base as u128 * base as u128) % modulus as u128) as u64;
        }
    }
    out
}

fn eval_poly(coefficients: &[u64], x: u64, modulus: u64, cost: &mut Cost) -> u64 {
    let mut out = 0;
    for coefficient in coefficients.iter().rev() {
        out = mul_mod(out, x, modulus, cost);
        out = add_mod(out, *coefficient, modulus, cost);
    }
    out
}

fn interpolate_012(values: [u64; 3], r: u64, cost: &mut Cost) -> Option<Vec<u64>> {
    let twice_f1 = mul_mod(2, values[1], r, cost);
    let numerator = sub_mod(add_mod(values[0], values[2], r, cost), twice_f1, r, cost);
    let inv_two = inv_mod(2, r, cost)?;
    let c2 = mul_mod(numerator, inv_two, r, cost);
    let c1 = sub_mod(sub_mod(values[1], values[0], r, cost), c2, r, cost);
    Some(vec![values[0], c1, c2])
}

fn linear_quadratic_roots(mut coefficients: Vec<u64>, r: u64, cost: &mut Cost) -> Option<Vec<u64>> {
    cost.root_calls += 1;
    coefficients.resize(3, 0);
    let c0 = coefficients[0];
    let c1 = coefficients[1];
    let c2 = coefficients[2];
    if c2 == 0 {
        if c1 == 0 {
            return Some(Vec::new());
        }
        let rhs = sub_mod(0, c0, r, cost);
        let inverse = inv_mod(c1, r, cost)?;
        return Some(vec![mul_mod(rhs, inverse, r, cost)]);
    }
    let four = add_mod(2, 2, r, cost);
    let discriminant = sub_mod(
        mul_mod(c1, c1, r, cost),
        mul_mod(mul_mod(four, c2, r, cost), c0, r, cost),
        r,
        cost,
    );
    let roots = tonelli_shanks(discriminant, r, cost)?;
    let denominator = inv_mod(mul_mod(2, c2, r, cost), r, cost)?;
    let mut output = BTreeSet::new();
    for root in roots {
        let numerator = sub_mod(sub_mod(0, c1, r, cost), root, r, cost);
        output.insert(mul_mod(numerator, denominator, r, cost));
        let numerator = add_mod(sub_mod(0, c1, r, cost), root, r, cost);
        output.insert(mul_mod(numerator, denominator, r, cost));
    }
    Some(output.into_iter().take(8).collect())
}

fn tonelli_shanks(value: u64, r: u64, cost: &mut Cost) -> Option<Vec<u64>> {
    if value == 0 {
        return Some(vec![0]);
    }
    if pow_mod(value, (r - 1) / 2, r, cost) != 1 {
        return Some(Vec::new());
    }
    if r % 4 == 3 {
        let root = pow_mod(value, (r + 1) / 4, r, cost);
        return Some(vec![root, r - root]);
    }
    let mut q = r - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut nonresidue = None;
    for z in 2..34 {
        if pow_mod(z, (r - 1) / 2, r, cost) == r - 1 {
            nonresidue = Some(z);
            break;
        }
    }
    let z = nonresidue?;
    let mut c = pow_mod(z, q, r, cost);
    let mut x = pow_mod(value, q.div_ceil(2), r, cost);
    let mut t = pow_mod(value, q, r, cost);
    let mut m = s;
    while t != 1 {
        let mut i = 1u32;
        let mut t_power = mul_mod(t, t, r, cost);
        while i < m && t_power != 1 {
            t_power = mul_mod(t_power, t_power, r, cost);
            i += 1;
        }
        if i == m {
            return None;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), r, cost);
        let b_squared = mul_mod(b, b, r, cost);
        x = mul_mod(x, b, r, cost);
        t = mul_mod(t, b_squared, r, cost);
        c = b_squared;
        m = i;
    }
    Some(vec![x, r - x])
}

fn recover_word<F>(r: u64, target_symbol: u64, mut query: F) -> Attempt
where
    F: FnMut(u64, u64, &mut Cost) -> u64,
{
    let mut cost = Cost::default();
    let mut transcript = Vec::new();
    let mut query_record = |a: u64, b: u64, cost: &mut Cost, query: &mut F| {
        cost.queries += 1;
        let symbol = query(a, b, cost);
        transcript.push(QueryRecord { a, b, symbol });
        symbol
    };
    if r <= 4 {
        return Attempt {
            status: "instance_too_small_for_held_out_line".into(),
            polynomial: None,
            transcript,
            roots_at_target: Vec::new(),
            roots_shifted: Vec::new(),
            candidates: Vec::new(),
            cost,
        };
    }
    let values = [
        query_record(0, 0, &mut cost, &mut query),
        query_record(1, 0, &mut cost, &mut query),
        query_record(2, 0, &mut cost, &mut query),
    ];
    let polynomial = match interpolate_012(values, r, &mut cost) {
        Some(value) => value,
        None => {
            return Attempt {
                status: "interpolation_failed".into(),
                polynomial: None,
                transcript,
                roots_at_target: Vec::new(),
                roots_shifted: Vec::new(),
                candidates: Vec::new(),
                cost,
            }
        }
    };
    for s in [3, 4] {
        let observed = query_record(s, 0, &mut cost, &mut query);
        if eval_poly(&polynomial, s, r, &mut cost) != observed {
            return Attempt {
                status: "high_degree_or_non_polynomial".into(),
                polynomial: Some(polynomial),
                transcript,
                roots_at_target: Vec::new(),
                roots_shifted: Vec::new(),
                candidates: Vec::new(),
                cost,
            };
        }
    }
    let mut at_target = polynomial.clone();
    at_target[0] = sub_mod(at_target[0], target_symbol, r, &mut cost);
    let roots_at_target = match linear_quadratic_roots(at_target, r, &mut cost) {
        Some(value) => value,
        None => {
            return Attempt {
                status: "root_budget_exhausted".into(),
                polynomial: Some(polynomial),
                transcript,
                roots_at_target: Vec::new(),
                roots_shifted: Vec::new(),
                candidates: Vec::new(),
                cost,
            }
        }
    };
    let shifted_symbol = query_record(1, 1, &mut cost, &mut query);
    let c0 = add_mod(
        add_mod(polynomial[0], polynomial[1], r, &mut cost),
        polynomial[2],
        r,
        &mut cost,
    );
    let c1 = add_mod(
        polynomial[1],
        mul_mod(2, polynomial[2], r, &mut cost),
        r,
        &mut cost,
    );
    let shifted_polynomial = vec![sub_mod(c0, shifted_symbol, r, &mut cost), c1, polynomial[2]];
    let roots_shifted = match linear_quadratic_roots(shifted_polynomial, r, &mut cost) {
        Some(value) => value,
        None => {
            return Attempt {
                status: "root_budget_exhausted".into(),
                polynomial: Some(polynomial),
                transcript,
                roots_at_target,
                roots_shifted: Vec::new(),
                candidates: Vec::new(),
                cost,
            }
        }
    };
    let mut candidates = BTreeSet::new();
    for left in &roots_at_target {
        for right in &roots_shifted {
            cost.list_operations += 1;
            if left == right {
                candidates.insert(*left);
            }
        }
    }
    Attempt {
        status: if candidates.is_empty() {
            "empty_root_list_intersection".into()
        } else {
            "root_candidates".into()
        },
        polynomial: Some(polynomial),
        transcript,
        roots_at_target,
        roots_shifted,
        candidates: candidates.into_iter().collect(),
        cost,
    }
}

fn actual_query(
    instance: &ToyInstance,
    response_target: &PublicPoint,
    a: u64,
    b: u64,
    cost: &mut Cost,
) -> u64 {
    let curve = instance.curve_params();
    let g = curve.generator();
    let target = Point::Affine {
        x: curve.fe(BigUint::from(response_target.x)),
        y: curve.fe(BigUint::from(response_target.y)),
    };
    let left = if a == 0 {
        Point::Infinity
    } else {
        cost.scalar_muls += 1;
        g.scalar_mul(&BigUint::from(a), &curve.a_fe())
    };
    let right = if b == 0 {
        Point::Infinity
    } else {
        cost.scalar_muls += 1;
        target.scalar_mul(&BigUint::from(b), &curve.a_fe())
    };
    let point = match (a == 0, b == 0) {
        (true, true) => Point::Infinity,
        (false, true) => left,
        (true, false) => right,
        (false, false) => {
            cost.group_adds += 1;
            left.add(&right, &curve.a_fe())
        }
    };
    encode_big_point(&point, instance.p)
}

fn encode_big_point(point: &Point, infinity_symbol: u64) -> u64 {
    point
        .x_coord()
        .and_then(|x| x.to_string().parse::<u64>().ok())
        .unwrap_or(infinity_symbol)
}

fn recover_actual_with_response(
    instance: &ToyInstance,
    target: PublicPoint,
    response_target: Option<PublicPoint>,
) -> ExperimentRow {
    let wrong_d_null = response_target.is_some();
    let arm = if wrong_d_null {
        "wrong_d_null"
    } else {
        "actual_candidate"
    };
    let mut row = ExperimentRow::new(format!("p{}", instance.p), arm, 0);
    row.instance = Some(instance.clone());
    row.target = Some(target);
    row.fixture_scalar_muls = if wrong_d_null { 2 } else { 1 };
    let wrong_target = response_target.unwrap_or(target);
    row.response_target = Some(wrong_target);
    let attempt = recover_word(instance.r, target.x, |a, b, cost| {
        actual_query(instance, &wrong_target, a, b, cost)
    });
    row.polynomial = attempt.polynomial.clone();
    row.transcript = attempt.transcript.clone();
    row.roots_at_target = attempt.roots_at_target.clone();
    row.roots_shifted = attempt.roots_shifted.clone();
    row.cost = attempt.cost;
    for scalar in &attempt.candidates {
        let mut replay_cost = Cost::default();
        if group_replay(
            instance,
            target,
            attempt.polynomial.as_deref(),
            &attempt.transcript,
            &attempt.roots_at_target,
            &attempt.roots_shifted,
            *scalar,
            &mut replay_cost,
        ) {
            row.exact = true;
            row.scalar = Some(*scalar);
            row.status = if wrong_d_null {
                "control_failure_wrong_d_accepted".into()
            } else {
                "exact".into()
            };
            row.cost.add_assign(&replay_cost);
            return row.finish();
        }
        row.cost.add_assign(&replay_cost);
    }
    row.status = if wrong_d_null && row.exact {
        "control_failure_wrong_d_accepted".into()
    } else if attempt.candidates.is_empty() {
        attempt.status
    } else {
        "certificate_failed".into()
    };
    row.finish()
}

#[cfg(test)]
fn recover_actual(
    instance: &ToyInstance,
    target: PublicPoint,
    wrong_d_null: bool,
) -> ExperimentRow {
    let response_target = if wrong_d_null {
        let scalar = if target == instance.g { 2 } else { 1 };
        Some(affine_mul_raw(instance, instance.g, scalar).expect("nonzero wrong-d target"))
    } else {
        None
    };
    recover_actual_with_response(instance, target, response_target)
}

fn direct_join(instance: &ToyInstance, target: PublicPoint) -> ExperimentRow {
    let mut row = ExperimentRow::new(format!("p{}", instance.p), "direct_join", 0);
    row.instance = Some(instance.clone());
    row.target = Some(target);
    row.fixture_scalar_muls = 1;
    row.full_enumeration_reference = true;
    let curve = instance.curve_params();
    let g = curve.generator();
    let mut join: HashMap<u64, Vec<u64>> = HashMap::new();
    let mut enumeration = Vec::with_capacity(instance.r as usize);
    for scalar in 0..instance.r {
        row.cost.scalar_muls += 1;
        let point = g.scalar_mul(&BigUint::from(scalar), &curve.a_fe());
        enumeration.push(encode_big_point(&point, instance.p));
        row.cost.list_operations += 1;
        join.entry(enumeration[scalar as usize])
            .or_default()
            .push(scalar);
    }
    row.enumeration = Some(enumeration);
    row.cost.list_operations += 1;
    let candidates = join.get(&target.x).cloned().unwrap_or_default();
    row.cost.list_operations += candidates.len() as u64;
    let expanded: Vec<u64> = candidates
        .iter()
        .flat_map(|scalar| [*scalar, (instance.r - *scalar) % instance.r])
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    for scalar in expanded {
        if scalar == 0 {
            continue;
        }
        if direct_replay(instance, target, scalar, &mut row.cost) {
            row.exact = true;
            row.scalar = Some(scalar);
            row.status = "exact".into();
            return row.finish();
        }
    }
    row.status = "direct_join_failed".into();
    row.finish()
}

fn direct_replay(
    instance: &ToyInstance,
    target: PublicPoint,
    scalar: u64,
    cost: &mut Cost,
) -> bool {
    let valid_input =
        charged_on_curve(instance, instance.g, cost) && charged_on_curve(instance, target, cost);
    let order_check = affine_mul_counted(instance, instance.g, instance.r, cost).is_none();
    let target_check = affine_mul_counted(instance, instance.g, scalar, cost) == Some(target);
    valid_input && order_check && target_check && scalar != 0 && scalar < instance.r
}

fn group_replay(
    instance: &ToyInstance,
    target: PublicPoint,
    polynomial: Option<&[u64]>,
    transcript: &[QueryRecord],
    roots_at_target: &[u64],
    roots_shifted: &[u64],
    scalar: u64,
    cost: &mut Cost,
) -> bool {
    let Some(polynomial) = polynomial else {
        return false;
    };
    let mut valid = scalar != 0 && scalar < instance.r;
    valid &= charged_on_curve(instance, instance.g, cost);
    valid &= charged_on_curve(instance, target, cost);
    valid &= affine_mul_counted(instance, instance.g, instance.r, cost).is_none();
    cost.list_operations += (roots_at_target.len() + roots_shifted.len()) as u64;
    valid &= roots_at_target.contains(&scalar) && roots_shifted.contains(&scalar);
    for record in transcript {
        let left = if record.a == 0 {
            None
        } else {
            affine_mul_counted(instance, instance.g, record.a, cost)
        };
        let right = if record.b == 0 {
            None
        } else {
            affine_mul_counted(instance, target, record.b, cost)
        };
        let point = match (left, right) {
            (None, None) => None,
            (Some(point), None) | (None, Some(point)) => Some(point),
            (Some(left), Some(right)) => {
                cost.group_adds += 1;
                affine_add_raw(instance, left, right)
            }
        };
        let symbol = point.map_or(instance.p, |point| point.x);
        valid &= symbol == record.symbol;
        let argument = add_mod(
            record.a,
            mul_mod(record.b, scalar, instance.r, cost),
            instance.r,
            cost,
        );
        valid &= eval_poly(polynomial, argument, instance.r, cost) == record.symbol;
    }
    valid &= affine_mul_counted(instance, instance.g, scalar, cost) == Some(target);
    valid
}

fn synthetic_replay(
    attempt: &Attempt,
    r: u64,
    planted: &[u64],
    d: u64,
    scalar: u64,
    cost: &mut Cost,
) -> bool {
    let mut valid = scalar == d && attempt.polynomial.as_deref() == Some(planted);
    for record in &attempt.transcript {
        let argument = add_mod(record.a, mul_mod(record.b, d, r, cost), r, cost);
        valid &= eval_poly(planted, argument, r, cost) == record.symbol;
    }
    valid
}

fn planted_positive(r: u64, replicate: u64, master: &[u8; 32]) -> ExperimentRow {
    let case_id = format!("synthetic_r{r}");
    let mut row = ExperimentRow::new(case_id.clone(), "planted_positive", replicate);
    let c0 = derive_u64(master, &case_id, "planted-c0", replicate) % r;
    let c2 = 1 + derive_u64(master, &case_id, "planted-c2", replicate) % (r - 1);
    let d = 1 + derive_u64(master, &case_id, "planted-d", replicate) % (r - 1);
    let planted = vec![c0, 0, c2];
    let target_symbol = eval_poly(&planted, d, r, &mut Cost::default());
    row.synthetic = Some(SyntheticFixture {
        modulus: r,
        target_symbol,
        polynomial: planted.clone(),
        scalar: d,
    });
    let attempt = recover_word(r, target_symbol, |a, b, cost| {
        let argument = add_mod(a, mul_mod(b, d, r, cost), r, cost);
        eval_poly(&planted, argument, r, cost)
    });
    row.polynomial = attempt.polynomial.clone();
    row.transcript = attempt.transcript.clone();
    row.roots_at_target = attempt.roots_at_target.clone();
    row.roots_shifted = attempt.roots_shifted.clone();
    row.cost = attempt.cost.clone();
    for scalar in &attempt.candidates {
        if synthetic_replay(&attempt, r, &planted, d, *scalar, &mut row.cost) {
            row.exact = true;
            row.scalar = Some(*scalar);
            row.status = "exact_synthetic".into();
            break;
        }
    }
    if !row.exact {
        row.status = "planted_control_failed".into();
    }
    let direct_units = 64 * (r + 2);
    row.direct_join_units = Some(direct_units);
    let queries_below = row.cost.queries < r;
    let muls_below = row.cost.scalar_muls < r;
    let units_below = row.cost.total_units() < direct_units;
    let below = row.exact && queries_below && muls_below && units_below;
    row.gate = Some(Gate {
        exact: row.exact,
        queries_below_r: queries_below,
        scalar_muls_below_r: muls_below,
        units_below_direct_join: units_below,
        no_candidate_enumeration: true,
        below_gate: below,
    });
    row.finish()
}

fn permutation_null(
    instance: &ToyInstance,
    target: PublicPoint,
    d: u64,
    replicate: u64,
    master: &[u8; 32],
) -> ExperimentRow {
    let mut base = Vec::new();
    for scalar in 0..instance.r {
        base.push(affine_mul_raw(instance, instance.g, scalar).map_or(instance.p, |point| point.x));
    }
    let mut indices: Vec<u64> = (0..instance.r).collect();
    let case_id = format!("p{}", instance.p);
    for i in (1..instance.r).rev() {
        let j = bounded_u64(
            master,
            &case_id,
            "permutation-fisher-yates",
            replicate,
            i + 1,
            i,
        );
        indices.swap(i as usize, j as usize);
    }
    let permutation = indices.clone();
    let mut permuted: Vec<u64> = indices
        .into_iter()
        .map(|index| base[index as usize])
        .collect();
    if permuted == base {
        let mut changed = false;
        for i in 0..instance.r as usize {
            for j in i + 1..instance.r as usize {
                if base[i] != base[j] {
                    permuted.swap(i, j);
                    changed = true;
                    break;
                }
            }
            if changed {
                break;
            }
        }
        assert!(changed, "nonconstant actual word must have an unequal pair");
    }
    let mut row = ExperimentRow::new(case_id, "random_permutation_null", replicate);
    row.instance = Some(instance.clone());
    row.target = Some(target);
    row.fixture_scalar_muls = instance.r + 1;
    row.permutation = Some(permutation);
    let attempt = recover_word(instance.r, target.x, |a, b, cost| {
        let argument = add_mod(a, mul_mod(b, d, instance.r, cost), instance.r, cost);
        permuted[argument as usize]
    });
    row.polynomial = attempt.polynomial.clone();
    row.transcript = attempt.transcript.clone();
    row.roots_at_target = attempt.roots_at_target.clone();
    row.roots_shifted = attempt.roots_shifted.clone();
    row.cost = attempt.cost;
    for scalar in &attempt.candidates {
        if group_replay(
            instance,
            target,
            attempt.polynomial.as_deref(),
            &attempt.transcript,
            &attempt.roots_at_target,
            &attempt.roots_shifted,
            *scalar,
            &mut row.cost,
        ) {
            row.exact = true;
            row.scalar = Some(*scalar);
            row.status = "control_failure_permutation_accepted".into();
            return row.finish();
        }
    }
    row.status = if attempt.candidates.is_empty() {
        attempt.status
    } else {
        "certificate_failed".into()
    };
    row.finish()
}

fn actual_case(
    instance: &ToyInstance,
    replicate: u64,
    master: &[u8; 32],
) -> (Vec<ExperimentRow>, bool) {
    let case_id = format!("p{}", instance.p);
    let d = 1 + derive_u64(master, &case_id, "target-d", replicate) % (instance.r - 1);
    let target = affine_mul_raw(instance, instance.g, d).expect("nonzero target");
    let mut candidate = recover_actual_with_response(instance, target, None);
    candidate.replicate = replicate;
    let mut direct = direct_join(instance, target);
    direct.replicate = replicate;
    let direct_units = direct.total_units;
    let queries_below = candidate.cost.queries < instance.r;
    let muls_below = candidate.cost.scalar_muls < instance.r;
    let units_below = candidate.cost.total_units() < direct_units;
    let below = candidate.exact && direct.exact && queries_below && muls_below && units_below;
    candidate.direct_join_units = Some(direct_units);
    candidate.gate = Some(Gate {
        exact: candidate.exact && direct.exact,
        queries_below_r: queries_below,
        scalar_muls_below_r: muls_below,
        units_below_direct_join: units_below,
        no_candidate_enumeration: true,
        below_gate: below,
    });
    let mut draw_index = 0;
    let wrong_d = loop {
        let delta = 1 + bounded_u64(
            master,
            &case_id,
            "wrong-d-delta",
            replicate,
            instance.r - 1,
            draw_index,
        );
        let wrong_d = (d + delta) % instance.r;
        if wrong_d != 0 {
            break wrong_d;
        }
        draw_index += 1;
    };
    let wrong_target =
        affine_mul_raw(instance, instance.g, wrong_d).expect("nonzero wrong-d target");
    let mut wrong = recover_actual_with_response(instance, target, Some(wrong_target));
    wrong.replicate = replicate;
    let permutation = permutation_null(instance, target, d, replicate, master);
    (
        vec![
            candidate.finish(),
            direct.finish(),
            wrong.finish(),
            permutation,
        ],
        below,
    )
}

fn run_panel(panel: &[u64], master: &[u8; 32], rows: &mut Vec<ExperimentRow>) -> (bool, usize) {
    let mut all_below = true;
    let mut eligible = 0;
    for p in panel {
        match discover_instance(*p) {
            Some(instance) => {
                if instance.r > 6 {
                    eligible += 1;
                }
                for replicate in REPLICATES {
                    let (mut case_rows, below) = actual_case(&instance, replicate, master);
                    rows.append(&mut case_rows);
                    if instance.r > 6 {
                        all_below &= below;
                    }
                }
            }
            None => {
                let mut row = ExperimentRow::new(format!("p{p}"), "instance_discovery", 0);
                row.status = "instance_unavailable".into();
                rows.push(row.finish());
            }
        }
    }
    (all_below, eligible)
}

pub fn run_frozen(master: &[u8; 32]) -> Vec<ExperimentRow> {
    let mut rows = Vec::new();
    let (all_below, eligible) = run_panel(&DIAGNOSTIC_P, master, &mut rows);
    let admitted = all_below && eligible != 0;
    if admitted {
        run_panel(&ESCALATION_P, master, &mut rows);
    } else {
        let mut row = ExperimentRow::new("escalation".into(), "escalation_decision", 0);
        row.status = "escalation_not_admitted".into();
        rows.push(row.finish());
    }
    for r in SYNTHETIC_R {
        for replicate in REPLICATES {
            rows.push(planted_positive(r, replicate, master));
        }
    }
    rows
}

fn discover_instance(p: u64) -> Option<ToyInstance> {
    if p < 3 || !is_prime(p) {
        return None;
    }
    for a in 0..p {
        for b in 0..p {
            let a_cubed = mul_raw(mul_raw(a, a, p), a, p);
            let discriminant = (4 * a_cubed % p + 27 * mul_raw(b, b, p) % p) % p;
            if discriminant == 0 {
                continue;
            }
            let r = point_count(p, a, b);
            if r <= p || !is_prime(r) {
                continue;
            }
            for x in 0..p {
                for y in 0..p {
                    let point = PublicPoint { x, y };
                    if on_curve_raw(p, a, b, point) {
                        return Some(ToyInstance {
                            p,
                            a,
                            b,
                            r,
                            g: point,
                        });
                    }
                }
            }
        }
    }
    None
}

fn point_count(p: u64, a: u64, b: u64) -> u64 {
    let mut count = 1;
    for x in 0..p {
        for y in 0..p {
            if on_curve_raw(p, a, b, PublicPoint { x, y }) {
                count += 1;
            }
        }
    }
    count
}

fn on_curve_raw(p: u64, a: u64, b: u64, point: PublicPoint) -> bool {
    let lhs = mul_raw(point.y, point.y, p);
    let rhs = (mul_raw(mul_raw(point.x, point.x, p), point.x, p) + mul_raw(a, point.x, p) + b) % p;
    lhs == rhs
}

fn charged_on_curve(instance: &ToyInstance, point: PublicPoint, cost: &mut Cost) -> bool {
    let lhs = mul_mod(point.y, point.y, instance.p, cost);
    let x_squared = mul_mod(point.x, point.x, instance.p, cost);
    let x_cubed = mul_mod(x_squared, point.x, instance.p, cost);
    let linear = mul_mod(instance.a, point.x, instance.p, cost);
    let rhs = add_mod(
        add_mod(x_cubed, linear, instance.p, cost),
        instance.b,
        instance.p,
        cost,
    );
    lhs == rhs
}

fn affine_mul_raw(
    instance: &ToyInstance,
    point: PublicPoint,
    mut scalar: u64,
) -> Option<PublicPoint> {
    let mut acc = None;
    let mut base = Some(point);
    while scalar != 0 {
        if scalar & 1 == 1 {
            acc = match (acc, base) {
                (None, _) => base,
                (Some(left), Some(right)) => affine_add_raw(instance, left, right),
                (Some(left), None) => Some(left),
            };
        }
        base = base.and_then(|value| affine_add_raw(instance, value, value));
        scalar >>= 1;
    }
    acc
}

fn affine_mul_counted(
    instance: &ToyInstance,
    point: PublicPoint,
    scalar: u64,
    cost: &mut Cost,
) -> Option<PublicPoint> {
    cost.scalar_muls += 1;
    affine_mul_raw(instance, point, scalar)
}

fn affine_add_raw(
    instance: &ToyInstance,
    left: PublicPoint,
    right: PublicPoint,
) -> Option<PublicPoint> {
    if left.x == right.x && (left.y + right.y).is_multiple_of(instance.p) {
        return None;
    }
    let slope = if left == right {
        let numerator = (3 * mul_raw(left.x, left.x, instance.p) + instance.a) % instance.p;
        let denominator = 2 * left.y % instance.p;
        mul_raw(numerator, inv_raw(denominator, instance.p)?, instance.p)
    } else {
        let numerator = (right.y + instance.p - left.y) % instance.p;
        let denominator = (right.x + instance.p - left.x) % instance.p;
        mul_raw(numerator, inv_raw(denominator, instance.p)?, instance.p)
    };
    let x = (mul_raw(slope, slope, instance.p) + 2 * instance.p - left.x - right.x) % instance.p;
    let y = (mul_raw(slope, (left.x + instance.p - x) % instance.p, instance.p) + instance.p
        - left.y)
        % instance.p;
    Some(PublicPoint { x, y })
}

fn inv_raw(value: u64, modulus: u64) -> Option<u64> {
    if value == 0 {
        return None;
    }
    let mut old_r = value as i128;
    let mut r = modulus as i128;
    let mut old_s = 1i128;
    let mut s = 0i128;
    while r != 0 {
        let quotient = old_r / r;
        (old_r, r) = (r, old_r - quotient * r);
        (old_s, s) = (s, old_s - quotient * s);
    }
    if old_r != 1 {
        return None;
    }
    Some(old_s.rem_euclid(modulus as i128) as u64)
}

fn mul_raw(a: u64, b: u64, modulus: u64) -> u64 {
    ((a as u128 * b as u128) % modulus as u128) as u64
}

fn is_prime(value: u64) -> bool {
    if value < 2 {
        return false;
    }
    if value.is_multiple_of(2) {
        return value == 2;
    }
    let mut divisor = 3;
    while divisor * divisor <= value {
        if value.is_multiple_of(divisor) {
            return false;
        }
        divisor += 2;
    }
    true
}

fn derive_u64(master: &[u8; 32], case_id: &str, stream: &str, replicate: u64) -> u64 {
    let domain = if stream == "target-d" || stream == "wrong-d-delta" {
        "target"
    } else if stream.starts_with("permutation-fisher-yates") {
        "permutation"
    } else if stream.starts_with("planted-") {
        "planted"
    } else {
        "schedule"
    };
    let mut input = Vec::new();
    input.extend_from_slice(format!("{STUDY_ID}/{domain}").as_bytes());
    input.push(0);
    input.extend_from_slice(case_id.as_bytes());
    input.push(0);
    input.extend_from_slice(stream.as_bytes());
    input.push(0);
    input.extend_from_slice(&replicate.to_le_bytes());
    input.push(0);
    input.extend_from_slice(&0u64.to_le_bytes());
    let hash = blake3::keyed_hash(master, &input);
    u64::from_le_bytes(hash.as_bytes()[..8].try_into().expect("eight bytes"))
}

fn bounded_u64(
    master: &[u8; 32],
    case_id: &str,
    stream: &str,
    replicate: u64,
    bound: u64,
    counter: u64,
) -> u64 {
    let full_range = 1u128 << 64;
    let threshold = full_range - full_range % bound as u128;
    let mut draw_counter = counter;
    loop {
        let draw = derive_u64(
            master,
            case_id,
            &format!("{stream}/{draw_counter}"),
            replicate,
        );
        if (draw as u128) < threshold {
            return draw % bound;
        }
        draw_counter += 1;
    }
}

#[derive(Clone, Debug)]
struct ReplayOutcome {
    ok: bool,
    message: String,
    cost: Cost,
}

fn replay_group_transcript(
    instance: &ToyInstance,
    response_target: PublicPoint,
    transcript: &[QueryRecord],
    cost: &mut Cost,
) -> bool {
    let mut valid = true;
    for record in transcript {
        let left = if record.a == 0 {
            None
        } else {
            affine_mul_counted(instance, instance.g, record.a, cost)
        };
        let right = if record.b == 0 {
            None
        } else {
            affine_mul_counted(instance, response_target, record.b, cost)
        };
        let point = match (left, right) {
            (None, None) => None,
            (Some(point), None) | (None, Some(point)) => Some(point),
            (Some(left), Some(right)) => {
                cost.group_adds += 1;
                affine_add_raw(instance, left, right)
            }
        };
        valid &= point.map_or(instance.p, |point| point.x) == record.symbol;
    }
    valid
}

fn replay_degree_screen(certificate: &ReplayCertificate, cost: &mut Cost) -> bool {
    let Some(instance) = &certificate.instance else {
        return false;
    };
    let (Some(target), Some(response_target), Some(polynomial)) = (
        certificate.target,
        certificate.response_target,
        certificate.polynomial.as_deref(),
    ) else {
        return false;
    };
    if certificate.scalar.is_some()
        || certificate.reason != "high_degree_or_non_polynomial"
        || certificate.transcript.len() != 4
    {
        return false;
    }
    let mut valid = charged_on_curve(instance, instance.g, cost)
        && charged_on_curve(instance, target, cost)
        && charged_on_curve(instance, response_target, cost);
    valid &= affine_mul_counted(instance, instance.g, instance.r, cost).is_none();
    valid &= replay_group_transcript(instance, response_target, &certificate.transcript, cost);
    if certificate.arm == "wrong_d_null" {
        valid &= target != response_target;
    }
    for (index, record) in certificate.transcript.iter().enumerate() {
        valid &= record.a == index as u64 && record.b == 0;
    }
    let values = [
        certificate.transcript[0].symbol,
        certificate.transcript[1].symbol,
        certificate.transcript[2].symbol,
    ];
    valid &= interpolate_012(values, instance.r, cost).as_deref() == Some(polynomial);
    valid &= eval_poly(polynomial, 3, instance.r, cost) != certificate.transcript[3].symbol;
    valid
}

fn replay_permutation(certificate: &ReplayCertificate, cost: &mut Cost) -> bool {
    let (Some(instance), Some(target), Some(indices), Some(polynomial)) = (
        &certificate.instance,
        certificate.target,
        certificate.permutation.as_deref(),
        certificate.polynomial.as_deref(),
    ) else {
        return false;
    };
    if certificate.scalar.is_some()
        || certificate.reason != "high_degree_or_non_polynomial"
        || certificate.transcript.len() != 4
        || indices.len() != instance.r as usize
    {
        return false;
    }
    let mut actual = Vec::with_capacity(instance.r as usize);
    for scalar in 0..instance.r {
        actual.push(
            affine_mul_counted(instance, instance.g, scalar, cost)
                .map_or(instance.p, |point| point.x),
        );
    }
    let unique: BTreeSet<u64> = indices.iter().copied().collect();
    cost.list_operations += indices.len() as u64;
    let permuted: Vec<u64> = indices
        .iter()
        .map(|index| actual.get(*index as usize).copied().unwrap_or(instance.p))
        .collect();
    let mut valid = unique.len() == instance.r as usize
        && indices.iter().all(|index| *index < instance.r)
        && permuted != actual;
    valid &= charged_on_curve(instance, target, cost);
    for (index, record) in certificate.transcript.iter().enumerate() {
        valid &= record.a == index as u64
            && record.b == 0
            && permuted.get(index) == Some(&record.symbol);
    }
    let values = [
        certificate.transcript[0].symbol,
        certificate.transcript[1].symbol,
        certificate.transcript[2].symbol,
    ];
    valid &= interpolate_012(values, instance.r, cost).as_deref() == Some(polynomial);
    valid &= eval_poly(polynomial, 3, instance.r, cost) != certificate.transcript[3].symbol;
    valid
}

fn replay_direct(certificate: &ReplayCertificate, cost: &mut Cost) -> bool {
    let (Some(instance), Some(target), Some(enumeration), Some(scalar)) = (
        &certificate.instance,
        certificate.target,
        certificate.enumeration.as_deref(),
        certificate.scalar,
    ) else {
        return false;
    };
    if certificate.reason != "exact"
        || enumeration.len() != instance.r as usize
        || scalar == 0
        || scalar >= instance.r
    {
        return false;
    }
    let mut valid = true;
    for (index, symbol) in enumeration.iter().enumerate() {
        valid &= affine_mul_counted(instance, instance.g, index as u64, cost)
            .map_or(instance.p, |point| point.x)
            == *symbol;
    }
    valid &= enumeration[scalar as usize] == target.x;
    valid &= enumeration[(instance.r - scalar) as usize % instance.r as usize] == target.x;
    cost.list_operations += 2;
    valid &= direct_replay(instance, target, scalar, cost);
    valid
}

fn replay_synthetic(certificate: &ReplayCertificate, cost: &mut Cost) -> bool {
    let (Some(fixture), Some(scalar), Some(polynomial)) = (
        certificate.synthetic.as_ref(),
        certificate.scalar,
        certificate.polynomial.as_deref(),
    ) else {
        return false;
    };
    let r = fixture.modulus;
    let mut valid = certificate.reason == "exact_synthetic"
        && scalar == fixture.scalar
        && polynomial == fixture.polynomial
        && scalar != 0
        && scalar < r;
    valid &= eval_poly(&fixture.polynomial, fixture.scalar, r, cost) == fixture.target_symbol;
    for record in &certificate.transcript {
        let argument = add_mod(record.a, mul_mod(record.b, scalar, r, cost), r, cost);
        valid &= eval_poly(polynomial, argument, r, cost) == record.symbol;
    }
    let mut at_target = polynomial.to_vec();
    at_target[0] = sub_mod(at_target[0], fixture.target_symbol, r, cost);
    let Some(roots_at_target) = linear_quadratic_roots(at_target, r, cost) else {
        return false;
    };
    let Some(second) = certificate
        .transcript
        .iter()
        .find(|record| record.a == 1 && record.b == 1)
    else {
        return false;
    };
    let c0 = add_mod(
        add_mod(polynomial[0], polynomial[1], r, cost),
        polynomial[2],
        r,
        cost,
    );
    let c1 = add_mod(polynomial[1], mul_mod(2, polynomial[2], r, cost), r, cost);
    let shifted = vec![sub_mod(c0, second.symbol, r, cost), c1, polynomial[2]];
    let Some(roots_shifted) = linear_quadratic_roots(shifted, r, cost) else {
        return false;
    };
    valid &= roots_at_target == certificate.roots_at_target;
    valid &= roots_shifted == certificate.roots_shifted;
    cost.list_operations += 2;
    valid &= roots_at_target.contains(&scalar) && roots_shifted.contains(&scalar);
    valid
}

fn replay_certificate(certificate: &ReplayCertificate) -> ReplayOutcome {
    let mut cost = Cost::default();
    let (ok, message) = match certificate.arm.as_str() {
        "actual_candidate" => {
            if let Some(scalar) = certificate.scalar {
                let ok = match (&certificate.instance, certificate.target) {
                    (Some(instance), Some(target)) => group_replay(
                        instance,
                        target,
                        certificate.polynomial.as_deref(),
                        &certificate.transcript,
                        &certificate.roots_at_target,
                        &certificate.roots_shifted,
                        scalar,
                        &mut cost,
                    ),
                    _ => false,
                };
                (ok, "actual_certificate")
            } else {
                (
                    replay_degree_screen(certificate, &mut cost),
                    "actual_degree_screen",
                )
            }
        }
        "wrong_d_null" => (
            replay_degree_screen(certificate, &mut cost),
            "wrong_d_base_word_degree_screen",
        ),
        "random_permutation_null" => (
            replay_permutation(certificate, &mut cost),
            "permutation_base_word_degree_screen",
        ),
        "direct_join" => (
            replay_direct(certificate, &mut cost),
            "direct_join_certificate",
        ),
        "planted_positive" => (
            replay_synthetic(certificate, &mut cost),
            "synthetic_algebraic_certificate",
        ),
        "escalation_decision" => (
            certificate.reason == "escalation_not_admitted"
                && certificate.scalar.is_none()
                && certificate.transcript.is_empty(),
            "escalation_decision",
        ),
        _ => (false, "unsupported_arm"),
    };
    ReplayOutcome {
        ok,
        message: message.into(),
        cost,
    }
}

fn valid_revision(revision: &str) -> bool {
    revision.len() == 40 && revision.bytes().all(|byte| byte.is_ascii_hexdigit())
}

fn write_new_jsonl<T: Serialize>(path: &PathBuf, values: &[T]) -> Result<(), String> {
    let mut output = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|e| format!("{}: {e}", path.display()))?;
    for value in values {
        serde_json::to_writer(&mut output, value).map_err(|e| e.to_string())?;
        output.write_all(b"\n").map_err(|e| e.to_string())?;
    }
    output.sync_all().map_err(|e| e.to_string())
}

#[derive(Args, Debug)]
pub struct RelationLocalDecoderV2CliArgs {
    #[arg(long)]
    pub protocol: PathBuf,
    #[arg(long)]
    pub seeds: PathBuf,
    #[arg(long)]
    pub output: PathBuf,
    #[arg(long)]
    pub source_revision: String,
}

pub fn run_v2_cli(args: &RelationLocalDecoderV2CliArgs) -> Result<Value, String> {
    let protocol =
        std::fs::read(&args.protocol).map_err(|e| format!("{}: {e}", args.protocol.display()))?;
    let seeds = std::fs::read(&args.seeds).map_err(|e| format!("{}: {e}", args.seeds.display()))?;
    if hex::encode(Sha256::digest(&protocol)) != PROTOCOL_V2_SHA256 {
        return Err("protocol SHA-256 does not match RLD-20261223-v2".into());
    }
    if hex::encode(Sha256::digest(&seeds)) != SEEDS_V2_SHA256 {
        return Err("seed manifest SHA-256 does not match RLD-20261223-v2".into());
    }
    if !valid_revision(&args.source_revision) {
        return Err("source revision must be 40 hexadecimal characters".into());
    }
    let manifest: Value = serde_json::from_slice(&seeds).map_err(|e| e.to_string())?;
    if manifest["study_id"] != EVIDENCE_STUDY_ID || manifest["replicate_ids"] != json!([0, 1, 2]) {
        return Err("v2 seed manifest identity or replicate panel changed".into());
    }
    let master_bytes = hex::decode(
        manifest["master_seed_hex"]
            .as_str()
            .ok_or("master_seed_hex must be a string")?,
    )
    .map_err(|e| e.to_string())?;
    let master: [u8; 32] = master_bytes
        .try_into()
        .map_err(|_| "master seed must be 32 bytes")?;
    let identity = EvidenceIdentity {
        schema: "rld.evidence-identity/v2".into(),
        study_id: EVIDENCE_STUDY_ID.into(),
        source_revision: args.source_revision.clone(),
        protocol_sha256: PROTOCOL_V2_SHA256.into(),
        seeds_sha256: SEEDS_V2_SHA256.into(),
        exact_command: format!(
            "target/release/ca-icx relation-local-decoder-v2 --protocol {} --seeds {} --output {} --source-revision {} --json",
            args.protocol.display(),
            args.seeds.display(),
            args.output.display(),
            args.source_revision
        ),
    };
    let mut rows = run_frozen(&master);
    for row in &mut rows {
        row.set_identity(&identity);
    }
    write_new_jsonl(&args.output, &rows)?;
    let certificate_count = rows.iter().filter(|row| row.certificate.is_some()).count();
    let control_failures = rows
        .iter()
        .filter(|row| row.status.starts_with("control_failure"))
        .count();
    let reference_failures = rows
        .iter()
        .filter(|row| row.arm == "direct_join" && !row.exact)
        .count();
    let planted_failures = rows
        .iter()
        .filter(|row| row.arm == "planted_positive" && !row.exact)
        .count();
    Ok(json!({
        "schema_version": 2,
        "operation": "relation_local_decoder_v2",
        "status": if control_failures + reference_failures + planted_failures == 0 { "complete" } else { "checks_failed" },
        "study_id": EVIDENCE_STUDY_ID,
        "identity": identity,
        "output": args.output,
        "rows": rows.len(),
        "certificates": certificate_count,
        "exact_actual": rows.iter().filter(|row| row.arm == "actual_candidate" && row.exact).count(),
        "control_failures": control_failures,
        "reference_failures": reference_failures,
        "planted_failures": planted_failures,
        "claim_status": "pcc:unverified"
    }))
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CertificateReplayRow {
    pub schema: String,
    pub source_identity: EvidenceIdentity,
    pub replay_identity: EvidenceIdentity,
    pub case_id: String,
    pub arm: String,
    pub replicate: u64,
    pub certificate_sha256: String,
    pub ok: bool,
    pub certificate_reason: String,
    pub replay_result: String,
    pub certificate_charged: Cost,
    pub certificate_units: u64,
    pub replay_cost: Cost,
    pub replay_units: u64,
}

#[derive(Args, Debug)]
pub struct RelationLocalReplayCliArgs {
    /// Emitted v2 experiment JSONL containing certificates.
    #[arg(long)]
    pub input: PathBuf,
    /// Fresh replay JSONL; never overwritten.
    #[arg(long)]
    pub output: PathBuf,
    #[arg(long)]
    pub source_revision: String,
}

fn replay_binding_ok(row: &ExperimentRow, certificate: &ReplayCertificate) -> bool {
    let expected_exact = certificate.scalar.is_some()
        && match certificate.arm.as_str() {
            "actual_candidate" | "direct_join" => certificate.reason == "exact",
            "planted_positive" => certificate.reason == "exact_synthetic",
            _ => false,
        };
    row.schema == "rld.experiment-row/v2"
        && certificate.schema == "rld.replay-certificate/v2"
        && row.study_id == EVIDENCE_STUDY_ID
        && row.identity.study_id == EVIDENCE_STUDY_ID
        && row.identity.schema == "rld.evidence-identity/v2"
        && valid_revision(&row.identity.source_revision)
        && row.identity.protocol_sha256 == PROTOCOL_V2_SHA256
        && row.identity.seeds_sha256 == SEEDS_V2_SHA256
        && !row.identity.exact_command.is_empty()
        && row.identity == certificate.identity
        && row.arm == certificate.arm
        && row.case_id == certificate.case_id
        && row.replicate == certificate.replicate
        && row.instance == certificate.instance
        && row.target == certificate.target
        && row.polynomial == certificate.polynomial
        && row.transcript == certificate.transcript
        && row.roots_at_target == certificate.roots_at_target
        && row.roots_shifted == certificate.roots_shifted
        && row.fixture_scalar_muls == certificate.fixture_scalar_muls
        && row.cost == certificate.charged
        && row.total_units == certificate.charged_units
        && row.total_units == row.cost.total_units()
        && certificate.charged_units == certificate.charged.total_units()
        && row.scalar == certificate.scalar
        && row.status == certificate.reason
        && row.exact == expected_exact
        && (expected_exact || certificate.scalar.is_none())
        && (row.arm != "direct_join" || row.full_enumeration_reference)
}

pub fn run_replay_cli(args: &RelationLocalReplayCliArgs) -> Result<Value, String> {
    if !valid_revision(&args.source_revision) {
        return Err("source revision must be 40 hexadecimal characters".into());
    }
    let bytes = std::fs::read(&args.input).map_err(|e| format!("{}: {e}", args.input.display()))?;
    let mut replay_rows = Vec::new();
    for line in bytes
        .split(|byte| *byte == b'\n')
        .filter(|line| !line.is_empty())
    {
        let row: ExperimentRow = serde_json::from_slice(line).map_err(|e| e.to_string())?;
        let certificate = row
            .certificate
            .as_ref()
            .ok_or("every v2 input row must contain a certificate")?;
        let outcome = replay_certificate(certificate);
        let binding_ok = replay_binding_ok(&row, certificate);
        let certificate_bytes = serde_json::to_vec(certificate).map_err(|e| e.to_string())?;
        let replay_identity = EvidenceIdentity {
            schema: "rld.evidence-identity/v2".into(),
            study_id: EVIDENCE_STUDY_ID.into(),
            source_revision: args.source_revision.clone(),
            protocol_sha256: certificate.identity.protocol_sha256.clone(),
            seeds_sha256: certificate.identity.seeds_sha256.clone(),
            exact_command: format!(
                "target/release/ca-icx relation-local-replay --input {} --output {} --source-revision {} --json",
                args.input.display(),
                args.output.display(),
                args.source_revision
            ),
        };
        replay_rows.push(CertificateReplayRow {
            schema: "rld.certificate-replay/v2".into(),
            source_identity: certificate.identity.clone(),
            replay_identity,
            case_id: row.case_id,
            arm: row.arm,
            replicate: row.replicate,
            certificate_sha256: hex::encode(Sha256::digest(&certificate_bytes)),
            ok: binding_ok && outcome.ok,
            certificate_reason: certificate.reason.clone(),
            replay_result: outcome.message,
            certificate_charged: certificate.charged.clone(),
            certificate_units: certificate.charged_units,
            replay_cost: outcome.cost.clone(),
            replay_units: outcome.cost.total_units(),
        });
    }
    if replay_rows.is_empty() {
        return Err("replay input has no rows".into());
    }
    write_new_jsonl(&args.output, &replay_rows)?;
    let replayed = replay_rows.iter().filter(|row| row.ok).count();
    Ok(json!({
        "schema_version": 2,
        "operation": "relation_local_certificate_replay",
        "status": if replayed == replay_rows.len() { "complete" } else { "checks_failed" },
        "study_id": EVIDENCE_STUDY_ID,
        "source_revision": args.source_revision,
        "input": args.input,
        "output": args.output,
        "rows": replay_rows.len(),
        "replayed": replayed,
        "claim_status": "pcc:unverified"
    }))
}

#[derive(Args, Debug)]
pub struct RelationLocalDecoderCliArgs {
    /// Frozen RLD-20261223-v1 protocol; its SHA-256 is pinned in the binary.
    #[arg(long)]
    pub protocol: PathBuf,
    /// Frozen seed manifest; its SHA-256 is pinned in the binary.
    #[arg(long)]
    pub seeds: PathBuf,
    /// Fresh JSONL output; an existing path is never overwritten.
    #[arg(long)]
    pub output: PathBuf,
}

pub fn run_cli(args: &RelationLocalDecoderCliArgs) -> Result<Value, String> {
    let protocol =
        std::fs::read(&args.protocol).map_err(|e| format!("{}: {e}", args.protocol.display()))?;
    let seeds = std::fs::read(&args.seeds).map_err(|e| format!("{}: {e}", args.seeds.display()))?;
    if hex::encode(Sha256::digest(&protocol)) != PROTOCOL_SHA256 {
        return Err("protocol SHA-256 does not match RLD-20261223-v1".into());
    }
    if hex::encode(Sha256::digest(&seeds)) != SEEDS_SHA256 {
        return Err("seed manifest SHA-256 does not match RLD-20261223-v1".into());
    }
    let manifest: Value = serde_json::from_slice(&seeds).map_err(|e| e.to_string())?;
    if manifest["study_id"] != STUDY_ID || manifest["replicate_ids"] != json!([0, 1, 2]) {
        return Err("seed manifest identity or replicate panel changed".into());
    }
    let master_bytes = hex::decode(
        manifest["master_seed_hex"]
            .as_str()
            .ok_or("master_seed_hex must be a string")?,
    )
    .map_err(|e| e.to_string())?;
    let master: [u8; 32] = master_bytes
        .try_into()
        .map_err(|_| "master seed must be 32 bytes")?;
    let rows = run_frozen(&master);
    let mut output = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&args.output)
        .map_err(|e| format!("{}: {e}", args.output.display()))?;
    for row in &rows {
        serde_json::to_writer(&mut output, row).map_err(|e| e.to_string())?;
        output.write_all(b"\n").map_err(|e| e.to_string())?;
    }
    output.sync_all().map_err(|e| e.to_string())?;
    let exact_actual = rows
        .iter()
        .filter(|row| row.arm == "actual_candidate" && row.exact)
        .count();
    let below_gate = rows
        .iter()
        .filter(|row| {
            row.arm == "actual_candidate" && row.gate.as_ref().is_some_and(|gate| gate.below_gate)
        })
        .count();
    let control_failures = rows
        .iter()
        .filter(|row| row.status.starts_with("control_failure"))
        .count();
    let planted_failures = rows
        .iter()
        .filter(|row| row.arm == "planted_positive" && !row.exact)
        .count();
    let reference_failures = rows
        .iter()
        .filter(|row| row.arm == "direct_join" && !row.exact)
        .count();
    let status = if control_failures + planted_failures + reference_failures == 0 {
        "complete"
    } else {
        "checks_failed"
    };
    Ok(json!({
        "schema_version": 1,
        "operation": "relation_local_decoder",
        "status": status,
        "study_id": STUDY_ID,
        "protocol_sha256": PROTOCOL_SHA256,
        "seeds_sha256": SEEDS_SHA256,
        "output": args.output,
        "rows": rows.len(),
        "actual_candidate_rows": rows.iter().filter(|row| row.arm == "actual_candidate").count(),
        "exact_actual": exact_actual,
        "below_gate": below_gate,
        "control_failures": control_failures,
        "planted_failures": planted_failures,
        "reference_failures": reference_failures,
        "claim_status": "pcc:unverified"
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn master() -> [u8; 32] {
        let hex = "7a2f90c14e6b38d59c02a17f46d8e31bb90574c2f61a8d039e54c2768ab1d903";
        hex::decode(hex).unwrap().try_into().unwrap()
    }

    #[test]
    fn discovered_instances_have_prime_order_and_coordinate_targets() {
        for p in DIAGNOSTIC_P {
            let Some(instance) = discover_instance(p) else {
                continue;
            };
            assert!(instance.r > instance.p);
            assert!(is_prime(instance.r));
            assert!(on_curve_raw(instance.p, instance.a, instance.b, instance.g));
            assert_eq!(affine_mul_raw(&instance, instance.g, instance.r), None);
            let curve = instance.curve_params();
            for scalar in 0..instance.r {
                let big = curve
                    .generator()
                    .scalar_mul(&BigUint::from(scalar), &curve.a_fe());
                let big_public = match big {
                    Point::Infinity => None,
                    Point::Affine { x, y } => Some(PublicPoint {
                        x: x.value.to_string().parse().unwrap(),
                        y: y.value.to_string().parse().unwrap(),
                    }),
                };
                assert_eq!(
                    big_public,
                    affine_mul_raw(&instance, instance.g, scalar),
                    "p={p} scalar={scalar} instance={instance:?}"
                );
            }
            let d = 1 + derive_u64(&master(), &format!("p{p}"), "target-d", 0) % (instance.r - 1);
            let target = affine_mul_raw(&instance, instance.g, d).unwrap();
            let direct = direct_join(&instance, target);
            assert!(direct.exact);
            assert_eq!(direct.scalar, Some(d));
        }
    }

    #[test]
    fn every_nonzero_coordinate_target_has_independent_group_replay() {
        let instance = discover_instance(3).expect("public order-seven toy");
        assert_eq!(instance.r, 7);
        for d in 1..instance.r {
            let target = affine_mul_raw(&instance, instance.g, d).expect("planted target");
            let row = direct_join(&instance, target);
            assert!(row.exact);
            assert_eq!(row.scalar, Some(d));
            assert!(!direct_replay(
                &instance,
                target,
                (d % instance.r) + 1,
                &mut Cost::default(),
            ));
        }
    }

    #[test]
    fn quadratic_roots_match_test_only_exhaustive_ground_truth() {
        for r in [7, 11, 17, 31, 61] {
            for c0 in 0..r.min(5) {
                for c1 in 0..r.min(4) {
                    for c2 in 0..r.min(3) {
                        let mut cost = Cost::default();
                        let roots = linear_quadratic_roots(vec![c0, c1, c2], r, &mut cost).unwrap();
                        let expected: BTreeSet<u64> = (0..r)
                            .filter(|x| eval_poly(&[c0, c1, c2], *x, r, &mut Cost::default()) == 0)
                            .collect();
                        if c1 == 0 && c2 == 0 && c0 == 0 {
                            assert!(roots.is_empty());
                        } else {
                            assert_eq!(roots.into_iter().collect::<BTreeSet<_>>(), expected);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn planted_quadratics_recover_below_the_synthetic_gate() {
        for r in SYNTHETIC_R {
            for replicate in REPLICATES {
                let row = planted_positive(r, replicate, &master());
                assert!(row.exact, "r={r} replicate={replicate}: {row:?}");
                assert!(row.gate.unwrap().below_gate);
                assert_eq!(row.cost.queries, 6);
                assert_eq!(row.cost.scalar_muls, 0);
            }
        }
    }

    #[test]
    fn wrong_d_and_permutation_nulls_fail_closed() {
        let instance = (0..DIAGNOSTIC_P.len())
            .find_map(|index| discover_instance(DIAGNOSTIC_P[index]))
            .expect("one toy instance");
        let d = 1;
        let target = affine_mul_raw(&instance, instance.g, d).unwrap();
        let wrong = recover_actual(&instance, target, true);
        assert!(!wrong.exact);
        assert_ne!(wrong.status, "control_failure_wrong_d_accepted");
        let permuted = permutation_null(&instance, target, d, 0, &master());
        assert!(!permuted.exact);
        assert_ne!(permuted.status, "control_failure_permutation_accepted");
    }

    #[test]
    fn wrong_d_null_reaches_root_extraction_and_is_rejected() {
        let r = 17;
        let planted = vec![2, 0, 3];
        let d = 4;
        let wrong_d = 2;
        let target_symbol = eval_poly(&planted, d, r, &mut Cost::default());
        let attempt = recover_word(r, target_symbol, |a, b, cost| {
            let response_d = if b == 0 { d } else { wrong_d };
            let argument = add_mod(a, mul_mod(b, response_d, r, cost), r, cost);
            eval_poly(&planted, argument, r, cost)
        });
        assert_eq!(attempt.cost.queries, 6);
        assert!(!attempt.roots_at_target.is_empty());
        assert!(!attempt.roots_shifted.is_empty());
        assert_eq!(attempt.candidates, vec![13]);
        for scalar in &attempt.candidates {
            assert!(!synthetic_replay(
                &attempt,
                r,
                &planted,
                d,
                *scalar,
                &mut Cost::default(),
            ));
        }
    }

    #[test]
    fn high_degree_word_stops_after_five_queries() {
        let r = 17;
        let word: Vec<u64> = (0..r).map(|s| (s * s * s + 3 * s + 1) % r).collect();
        let attempt = recover_word(r, word[2], |a, b, cost| {
            let argument = add_mod(a, mul_mod(b, 2, r, cost), r, cost);
            word[argument as usize]
        });
        assert_eq!(attempt.status, "high_degree_or_non_polynomial");
        assert_eq!(attempt.cost.queries, 4);
        assert!(attempt.roots_at_target.is_empty());
    }

    #[test]
    fn replay_rejects_a_tampered_transcript() {
        let row = planted_positive(17, 0, &master());
        let polynomial = row.polynomial.unwrap();
        let mut transcript = row.transcript;
        transcript[0].symbol = (transcript[0].symbol + 1) % 17;
        let valid = synthetic_replay(
            &Attempt {
                status: String::new(),
                polynomial: Some(polynomial.clone()),
                transcript,
                roots_at_target: vec![row.scalar.unwrap()],
                roots_shifted: vec![row.scalar.unwrap()],
                candidates: vec![row.scalar.unwrap()],
                cost: Cost::default(),
            },
            17,
            &polynomial,
            row.scalar.unwrap(),
            row.scalar.unwrap(),
            &mut Cost::default(),
        );
        assert!(!valid);
    }

    #[test]
    fn every_emitted_certificate_replays_without_regenerating_fixtures() {
        let identity = EvidenceIdentity::test();
        let mut rows = run_frozen(&master());
        for row in &mut rows {
            row.set_identity(&identity);
        }
        for row in &rows {
            let certificate = row.certificate.as_ref().expect("certificate");
            assert_eq!(row.replicate, certificate.replicate);
            assert_eq!(row.cost, certificate.charged);
            assert_eq!(row.total_units, certificate.charged_units);
            assert!(
                replay_certificate(certificate).ok,
                "{} {}: {:?}",
                row.arm,
                row.case_id,
                certificate
            );
        }
        let direct = rows.iter().find(|row| row.arm == "direct_join").unwrap();
        let mut tampered = direct.certificate.clone().unwrap();
        tampered.scalar =
            Some((tampered.scalar.unwrap() % tampered.instance.as_ref().unwrap().r) + 1);
        assert!(!replay_certificate(&tampered).ok);
        let synthetic = rows
            .iter()
            .find(|row| row.arm == "planted_positive")
            .unwrap();
        let mut tampered = synthetic.certificate.clone().unwrap();
        tampered.transcript[0].symbol =
            (tampered.transcript[0].symbol + 1) % tampered.synthetic.as_ref().unwrap().modulus;
        assert!(!replay_certificate(&tampered).ok);
    }

    #[test]
    fn row_binding_rejects_target_transcript_and_exact_mismatches() {
        let identity = EvidenceIdentity::test();
        let mut rows = run_frozen(&master());
        for row in &mut rows {
            row.set_identity(&identity);
        }
        for row in &rows {
            assert!(replay_binding_ok(row, row.certificate.as_ref().unwrap()));
        }

        let actual = rows
            .iter()
            .find(|row| row.arm == "actual_candidate")
            .unwrap();
        let mut target_tampered = actual.clone();
        let mut target = target_tampered.target.unwrap();
        target.x = (target.x + 1) % target_tampered.instance.as_ref().unwrap().p;
        target_tampered.target = Some(target);
        assert!(!replay_binding_ok(
            &target_tampered,
            target_tampered.certificate.as_ref().unwrap()
        ));

        let mut transcript_tampered = actual.clone();
        transcript_tampered.transcript[0].symbol =
            (transcript_tampered.transcript[0].symbol + 1) % actual.instance.as_ref().unwrap().r;
        assert!(!replay_binding_ok(
            &transcript_tampered,
            transcript_tampered.certificate.as_ref().unwrap()
        ));

        let mut exact_tampered = actual.clone();
        exact_tampered.exact = true;
        assert!(!replay_binding_ok(
            &exact_tampered,
            exact_tampered.certificate.as_ref().unwrap()
        ));

        let direct = rows.iter().find(|row| row.arm == "direct_join").unwrap();
        let mut positive_exact_tampered = direct.clone();
        positive_exact_tampered.exact = false;
        assert!(!replay_binding_ok(
            &positive_exact_tampered,
            positive_exact_tampered.certificate.as_ref().unwrap()
        ));
    }

    #[test]
    fn frozen_panel_replays_semantically() {
        let first = run_frozen(&master());
        let second = run_frozen(&master());
        assert_eq!(first, second);
        assert!(first
            .iter()
            .any(|row| row.status == "escalation_not_admitted"
                || row.arm == "actual_candidate"
                    && row.gate.as_ref().is_some_and(|gate| gate.below_gate)));
        assert!(first
            .iter()
            .all(|row| row.arm != "actual_candidate" || row.cost.queries <= 6));
    }
}
