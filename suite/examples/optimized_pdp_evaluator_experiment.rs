//! Deterministic, small-prime oracle for the evaluators in
//! `research/optimized_pdp_evaluator_20261218/PROTOCOL_V2.md`.
//!
//! This is deliberately a correctness experiment, not a benchmark.  It uses
//! canonical `u64` field elements (not Montgomery arithmetic), exhaustive toy
//! targets, and an independent affine group-law verifier.  Frozen instances,
//! Lean proofs, SIMD, rho, linear algebra/descent, and statistical decision
//! gates are outside this example's scope.
//!
//! Run with `cargo run --example optimized_pdp_evaluator_experiment` and replay
//! the emitted JSONL with `... -- replay replay.jsonl`.

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha20Rng;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::error::Error;
use std::fmt;
use std::fs;
use std::io::{self, Write};
use std::path::Path;

const SEED: [u8; 32] = [0x3d; 32];
const FACTOR_BASE_LEN: usize = 12;
const NATURAL_TARGETS: usize = 16;
const PLANTED_PER_CLASS: usize = 4;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Serialize, Deserialize)]
struct Fp(u64);

#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    order: u64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Serialize, Deserialize)]
struct Affine {
    x: Fp,
    y: Fp,
}

type Point = Option<Affine>;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Serialize, Deserialize)]
struct Counters {
    m: u64,
    s: u64,
    i: u64,
    e: u64,
    a: u64,
    loads: u64,
    probes: u64,
    resultants: u64,
    horner_steps: u64,
}

impl Counters {
    fn delta(self, before: Self) -> Self {
        Self {
            m: self.m - before.m,
            s: self.s - before.s,
            i: self.i - before.i,
            e: self.e - before.e,
            a: self.a - before.a,
            loads: self.loads - before.loads,
            probes: self.probes - before.probes,
            resultants: self.resultants - before.resultants,
            horner_steps: self.horner_steps - before.horner_steps,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
enum Arm {
    A0,
    A1,
    A2Aff,
    A2Proj,
    A3,
}

const ARMS: [Arm; 5] = [Arm::A0, Arm::A1, Arm::A2Aff, Arm::A2Proj, Arm::A3];

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
enum Class {
    G,
    D,
    H,
    T,
}

#[derive(Clone, Debug, Eq, PartialEq, Ord, PartialOrd, Serialize, Deserialize)]
struct Relation {
    indices: Vec<usize>,
    signs: Vec<i8>,
    class: Class,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
enum Origin {
    Natural,
    PlantedG,
    PlantedD,
    PlantedH,
    PlantedT,
}

impl Origin {
    fn planted_class(self) -> Option<Class> {
        match self {
            Origin::Natural => None,
            Origin::PlantedG => Some(Class::G),
            Origin::PlantedD => Some(Class::D),
            Origin::PlantedH => Some(Class::H),
            Origin::PlantedT => Some(Class::T),
        }
    }
}

#[derive(Clone, Debug)]
struct Target {
    point: Affine,
    origin: Origin,
    planted_witness: Option<Relation>,
}

#[derive(Clone, Debug, Default, Eq, PartialEq, Serialize, Deserialize)]
struct MultimapStats {
    multi_entry_keys: usize,
    max_chain: usize,
    low_bit_hits: u64,
    low_bit_false_hits: u64,
    full_key_hits: u64,
    entries_processed: u64,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
struct ArmOutput {
    relations: Vec<Relation>,
    relation_digest: String,
    counters: Counters,
    multimap: Option<MultimapStats>,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
struct Metadata {
    format: String,
    scope: String,
    seed: String,
    prng: String,
    backend: String,
    oracle_code_path: String,
    oracle_code_blake3: String,
    instance_digest: String,
    protocol_status: String,
    curve: Curve,
    factor_base: Vec<Affine>,
    setup_counters: BTreeMap<Arm, Counters>,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
struct TargetRecord {
    target_index: usize,
    target: Affine,
    origin: Origin,
    planted_witness: Option<Relation>,
    planted_recalled: Option<bool>,
    planting_collision: bool,
    oracle_digest: String,
    oracle_raw_combinations: usize,
    oracle_canonical_relations: usize,
    byte_exact: bool,
    all_verified: bool,
    arms: BTreeMap<Arm, ArmOutput>,
}

#[derive(Clone, Debug, Default, Eq, PartialEq, Serialize, Deserialize)]
struct Summary {
    targets: usize,
    natural: usize,
    planted_g: usize,
    planted_d: usize,
    planted_h: usize,
    planted_t: usize,
    all_byte_exact: bool,
    all_oracle_exact: bool,
    all_verified: bool,
    all_planted_recalled: bool,
    planting_collisions: usize,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(tag = "record", rename_all = "snake_case")]
enum ReplayRecord {
    Metadata(Metadata),
    Target(TargetRecord),
    Summary(Summary),
}

#[derive(Debug)]
struct ExperimentError(String);

impl fmt::Display for ExperimentError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl Error for ExperimentError {}

fn require(condition: bool, message: impl Into<String>) -> Result<(), ExperimentError> {
    if condition {
        Ok(())
    } else {
        Err(ExperimentError(message.into()))
    }
}

impl Curve {
    fn add(&self, x: Fp, y: Fp, c: &mut Counters) -> Fp {
        c.a += 1;
        Fp((x.0 + y.0) % self.p)
    }

    fn sub(&self, x: Fp, y: Fp, c: &mut Counters) -> Fp {
        c.a += 1;
        Fp((x.0 + self.p - y.0) % self.p)
    }

    fn neg(&self, x: Fp, c: &mut Counters) -> Fp {
        c.a += 1;
        if x.0 == 0 {
            x
        } else {
            Fp(self.p - x.0)
        }
    }

    fn double(&self, x: Fp, c: &mut Counters) -> Fp {
        c.a += 1;
        Fp((2 * x.0) % self.p)
    }

    fn mul(&self, x: Fp, y: Fp, c: &mut Counters) -> Fp {
        c.m += 1;
        Fp(((x.0 as u128 * y.0 as u128) % self.p as u128) as u64)
    }

    fn square(&self, x: Fp, c: &mut Counters) -> Fp {
        c.s += 1;
        Fp(((x.0 as u128 * x.0 as u128) % self.p as u128) as u64)
    }

    fn equal(&self, x: Fp, y: Fp, c: &mut Counters) -> bool {
        c.e += 1;
        x == y
    }

    fn f(&self, x: Fp) -> Fp {
        let x2 = ((x.0 as u128 * x.0 as u128) % self.p as u128) as u64;
        let x3 = ((x2 as u128 * x.0 as u128) % self.p as u128) as u64;
        Fp((x3 + self.a * x.0 + self.b) % self.p)
    }

    fn contains(&self, q: Affine) -> bool {
        let y2 = (q.y.0 as u128 * q.y.0 as u128) % self.p as u128;
        y2 == self.f(q.x).0 as u128
    }
}

fn mod_pow(mut x: u64, mut e: u64, p: u64) -> u64 {
    let mut out = 1u64;
    while e != 0 {
        if e & 1 == 1 {
            out = ((out as u128 * x as u128) % p as u128) as u64;
        }
        x = ((x as u128 * x as u128) % p as u128) as u64;
        e >>= 1;
    }
    out
}

fn mod_inverse(x: u64, p: u64) -> Option<u64> {
    (x != 0).then(|| mod_pow(x, p - 2, p))
}

fn neg_point(curve: &Curve, p: Affine) -> Affine {
    Affine {
        x: p.x,
        y: if p.y.0 == 0 { p.y } else { Fp(curve.p - p.y.0) },
    }
}

/// Reference affine law used to construct inputs and recover witnesses.
fn group_add(curve: &Curve, p: Point, q: Point) -> Point {
    match (p, q) {
        (None, r) => r,
        (r, None) => r,
        (Some(p), Some(q)) => {
            if p.x == q.x && (p.y.0 + q.y.0) % curve.p == 0 {
                return None;
            }
            let lambda = if p == q {
                let numerator = (3 * p.x.0 * p.x.0 + curve.a) % curve.p;
                let denominator = mod_inverse(2 * p.y.0 % curve.p, curve.p)?;
                numerator * denominator % curve.p
            } else {
                let numerator = (q.y.0 + curve.p - p.y.0) % curve.p;
                let denominator = mod_inverse((q.x.0 + curve.p - p.x.0) % curve.p, curve.p)?;
                numerator * denominator % curve.p
            };
            let x = (lambda * lambda + 2 * curve.p - p.x.0 - q.x.0) % curve.p;
            let y = (lambda * (p.x.0 + curve.p - x) + curve.p - p.y.0) % curve.p;
            Some(Affine { x: Fp(x), y: Fp(y) })
        }
    }
}

/// Counted affine law used only for setup.  Its inversions are explicit raw
/// units; the uncounted reference law remains independent of the ledgers.
fn counted_group_add(curve: &Curve, p: Point, q: Point, c: &mut Counters) -> Point {
    match (p, q) {
        (None, r) => r,
        (r, None) => r,
        (Some(p), Some(q)) => {
            if p.x == q.x && curve.add(p.y, q.y, c).0 == 0 {
                return None;
            }
            let lambda = if p == q {
                let x2 = curve.square(p.x, c);
                let numerator = curve.add(curve.add(curve.double(x2, c), x2, c), Fp(curve.a), c);
                let denominator = curve.double(p.y, c);
                c.i += 1;
                curve.mul(
                    numerator,
                    Fp(mod_inverse(denominator.0, curve.p).unwrap()),
                    c,
                )
            } else {
                let numerator = curve.sub(q.y, p.y, c);
                let denominator = curve.sub(q.x, p.x, c);
                c.i += 1;
                curve.mul(
                    numerator,
                    Fp(mod_inverse(denominator.0, curve.p).unwrap()),
                    c,
                )
            };
            let x = curve.sub(curve.sub(curve.square(lambda, c), p.x, c), q.x, c);
            let y = curve.sub(curve.mul(lambda, curve.sub(p.x, x, c), c), p.y, c);
            Some(Affine { x, y })
        }
    }
}

fn group_neg(curve: &Curve, p: Point) -> Point {
    p.map(|q| neg_point(curve, q))
}

fn group_mul(curve: &Curve, mut k: u64, mut p: Point) -> Point {
    let mut out = None;
    while k != 0 {
        if k & 1 == 1 {
            out = group_add(curve, out, p);
        }
        p = group_add(curve, p, p);
        k >>= 1;
    }
    out
}

/// Independent verification law.  It intentionally does not call `group_add`,
/// the S3 code, any evaluator, or any table constructor.
fn independent_add(curve: &Curve, left: Point, right: Point) -> Point {
    let (Some(p), Some(q)) = (left, right) else {
        return left.or(right);
    };
    if p.x.0 == q.x.0 {
        if p.y.0 == 0 || (p.y.0 + q.y.0) % curve.p == 0 {
            return None;
        }
        let inv = mod_pow(2 * p.y.0 % curve.p, curve.p - 2, curve.p);
        let slope = ((3 * p.x.0 % curve.p) * p.x.0 % curve.p + curve.a) * inv % curve.p;
        let xr = (slope * slope % curve.p + curve.p - (2 * p.x.0) % curve.p) % curve.p;
        let yr = (slope * ((p.x.0 + curve.p - xr) % curve.p) % curve.p + curve.p - p.y.0) % curve.p;
        Some(Affine {
            x: Fp(xr),
            y: Fp(yr),
        })
    } else {
        let dx = (q.x.0 + curve.p - p.x.0) % curve.p;
        let dy = (q.y.0 + curve.p - p.y.0) % curve.p;
        let slope = dy * mod_pow(dx, curve.p - 2, curve.p) % curve.p;
        let xr = (slope * slope % curve.p + 2 * curve.p - p.x.0 - q.x.0) % curve.p;
        let yr = (slope * ((p.x.0 + curve.p - xr) % curve.p) % curve.p + curve.p - p.y.0) % curve.p;
        Some(Affine {
            x: Fp(xr),
            y: Fp(yr),
        })
    }
}

fn independent_verify(curve: &Curve, base: &[Affine], target: Affine, relation: &Relation) -> bool {
    if relation.indices.len() != relation.signs.len()
        || relation.indices.is_empty()
        || !relation.signs.iter().all(|s| s.abs() == 1)
    {
        return false;
    }
    let mut sum = None;
    for (&index, &sign) in relation.indices.iter().zip(&relation.signs) {
        let Some(&p) = base.get(index) else {
            return false;
        };
        sum = independent_add(
            curve,
            sum,
            Some(if sign == 1 { p } else { neg_point(curve, p) }),
        );
    }
    sum == Some(target)
}

/// Canonicalize raw three-term representations into distinct coefficient vectors.
/// Repeated indices are accumulated before sorting, so cancellation and mixed
/// all-equal signs become T rather than spurious D/H relations.
fn canonical_relations(relations: Vec<Relation>) -> Vec<Relation> {
    let mut canonical = Vec::with_capacity(relations.len());
    for relation in relations {
        assert_eq!(relation.indices.len(), relation.signs.len());
        let mut coefficients = BTreeMap::<usize, i16>::new();
        for (&index, &sign) in relation.indices.iter().zip(&relation.signs) {
            assert!(sign == 1 || sign == -1);
            *coefficients.entry(index).or_default() += i16::from(sign);
        }
        coefficients.retain(|_, coefficient| *coefficient != 0);
        assert!(
            !coefficients.is_empty(),
            "zero is not a PDP3 relation vector"
        );
        let class = match coefficients.len() {
            3 => Class::G,
            2 => Class::D,
            1 if coefficients.values().next().unwrap().abs() == 3 => Class::H,
            1 if coefficients.values().next().unwrap().abs() == 1 => Class::T,
            _ => panic!("invalid canonical PDP3 coefficient vector"),
        };
        assert!(coefficients.values().all(|coefficient| {
            (1..=3).contains(&coefficient.abs())
                && (class != Class::G || coefficient.abs() == 1)
                && (class != Class::D || coefficient.abs() <= 2)
        }));
        let mut indices = Vec::new();
        let mut signs = Vec::new();
        for (index, coefficient) in coefficients {
            let sign = if coefficient > 0 { 1 } else { -1 };
            for _ in 0..coefficient.abs() {
                indices.push(index);
                signs.push(sign);
            }
        }
        canonical.push(Relation {
            indices,
            signs,
            class,
        });
    }
    canonical.sort();
    canonical.dedup();
    canonical
}

fn relation_bytes(relations: &[Relation]) -> Vec<u8> {
    let mut out = Vec::new();
    out.extend_from_slice(b"PDP3-RELATIONS-v1\0");
    out.extend_from_slice(&(relations.len() as u64).to_le_bytes());
    for relation in relations {
        out.push(match relation.class {
            Class::G => 0,
            Class::D => 1,
            Class::H => 2,
            Class::T => 3,
        });
        out.push(relation.indices.len() as u8);
        for (&index, &sign) in relation.indices.iter().zip(&relation.signs) {
            out.extend_from_slice(&(index as u32).to_le_bytes());
            out.push(if sign == 1 { 1 } else { 255 });
        }
    }
    out
}

fn digest(relations: &[Relation]) -> String {
    blake3::hash(&relation_bytes(relations))
        .to_hex()
        .to_string()
}

fn toy_curve() -> Curve {
    // #E(F_67) = 73, prime; the embedding degree of 67 modulo 73 is 72.
    Curve {
        p: 67,
        a: 0,
        b: 2,
        order: 73,
    }
}

#[cfg(test)]
fn nonzero_a_non_cm_curves() -> [Curve; 2] {
    // Both have prime order, N != p, embedding degree >20, A != 0, and j
    // outside the thirteen rational CM j-invariants reduced modulo 67.
    // B=24 is a square and B=41 is a nonsquare modulo 67.
    [
        Curve {
            p: 67,
            a: 1,
            b: 24,
            order: 71,
        },
        Curve {
            p: 67,
            a: 1,
            b: 41,
            order: 59,
        },
    ]
}

fn factor_base(curve: &Curve, n: usize) -> Vec<Affine> {
    let mut out = Vec::new();
    for x in 0..curve.p {
        let f = curve.f(Fp(x));
        if f.0 == 0 || mod_pow(f.0, (curve.p - 1) / 2, curve.p) != 1 {
            continue;
        }
        let y = (0..curve.p).find(|&y| y * y % curve.p == f.0).unwrap();
        out.push(Affine {
            x: Fp(x),
            y: Fp(y.min(curve.p - y)),
        });
        if out.len() == n {
            break;
        }
    }
    assert_eq!(
        out.len(),
        n,
        "toy curve has insufficient factor-base points"
    );
    out
}

fn toy_rng(context: &str) -> ChaCha20Rng {
    let key = blake3::derive_key(&format!("experiment-seeds/v2/{context}"), &SEED);
    ChaCha20Rng::from_seed(key)
}

fn deterministic_targets(
    curve: &Curve,
    base: &[Affine],
    natural: usize,
    planted: usize,
) -> Vec<Target> {
    let mut rng = toy_rng("targets/toy/0");
    let generator = Some(base[0]);
    let mut targets = Vec::new();
    while targets.len() < natural {
        let scalar = rng.gen_range(1..curve.order);
        if let Some(point) = group_mul(curve, scalar, generator) {
            targets.push(Target {
                point,
                origin: Origin::Natural,
                planted_witness: None,
            });
        }
    }
    let mut rng = toy_rng("planted/toy/0");
    for _ in 0..planted {
        let (point, indices, signs) = loop {
            let mut indices = BTreeSet::new();
            while indices.len() < 3 {
                indices.insert(rng.gen_range(0..base.len()));
            }
            let indices: Vec<_> = indices.into_iter().collect();
            let signs: Vec<i8> = (0..3)
                .map(|_| if rng.gen_bool(0.5) { 1 } else { -1 })
                .collect();
            let mut point = None;
            for (&index, &sign) in indices.iter().zip(&signs) {
                let p = Some(base[index]);
                point = group_add(
                    curve,
                    point,
                    if sign == 1 { p } else { group_neg(curve, p) },
                );
            }
            if let Some(point) = point {
                break (point, indices, signs);
            }
        };
        targets.push(Target {
            point,
            origin: Origin::PlantedG,
            planted_witness: Some(Relation {
                indices,
                signs,
                class: Class::G,
            }),
        });

        let i = rng.gen_range(0..base.len());
        let mut k = rng.gen_range(0..base.len());
        while k == i {
            k = rng.gen_range(0..base.len());
        }
        let first_sign = if rng.gen_bool(0.5) { 1 } else { -1 };
        let third_sign = if rng.gen_bool(0.5) { 1 } else { -1 };
        let first = if first_sign == 1 {
            Some(base[i])
        } else {
            group_neg(curve, Some(base[i]))
        };
        let third = if third_sign == 1 {
            Some(base[k])
        } else {
            group_neg(curve, Some(base[k]))
        };
        let point = group_add(curve, group_add(curve, first, first), third).unwrap();
        targets.push(Target {
            point,
            origin: Origin::PlantedD,
            planted_witness: Some(
                canonical_relations(vec![Relation {
                    indices: vec![i, i, k],
                    signs: vec![first_sign, first_sign, third_sign],
                    class: Class::D,
                }])
                .remove(0),
            ),
        });

        let k = rng.gen_range(0..base.len());
        let sign = if rng.gen_bool(0.5) { 1 } else { -1 };
        let mut point = group_mul(curve, 3, Some(base[k])).unwrap();
        if sign == -1 {
            point = neg_point(curve, point);
        }
        targets.push(Target {
            point,
            origin: Origin::PlantedH,
            planted_witness: Some(Relation {
                indices: vec![k, k, k],
                signs: vec![sign; 3],
                class: Class::H,
            }),
        });

        let k = rng.gen_range(0..base.len());
        let sign = if rng.gen_bool(0.5) { 1 } else { -1 };
        let point = if sign == 1 {
            base[k]
        } else {
            neg_point(curve, base[k])
        };
        targets.push(Target {
            point,
            origin: Origin::PlantedT,
            planted_witness: Some(Relation {
                indices: vec![k],
                signs: vec![sign],
                class: Class::T,
            }),
        });
    }
    targets
}

#[derive(Clone, Copy)]
struct Coefficients {
    a2: Fp,
    a1: Fp,
    a0: Fp,
}

fn s3(curve: &Curve, p: Affine, q: Affine, c: &mut Counters) -> Coefficients {
    let m = curve.mul(p.x, q.x, c);
    let sum = curve.add(p.x, q.x, c);
    let a2 = curve.square(curve.sub(p.x, q.x, c), c);
    let ma = curve.add(m, Fp(curve.a), c);
    let a1 = curve.neg(
        curve.add(
            curve.double(curve.mul(sum, ma, c), c),
            Fp((4 * curve.b) % curve.p),
            c,
        ),
        c,
    );
    let a0 = curve.sub(
        curve.square(curve.sub(m, Fp(curve.a), c), c),
        curve.mul(Fp((4 * curve.b) % curve.p), sum, c),
        c,
    );
    Coefficients { a2, a1, a0 }
}

fn resultant(curve: &Curve, a: Coefficients, b: Coefficients, c: &mut Counters) -> Fp {
    c.resultants += 1;
    let p = curve.sub(curve.mul(a.a2, b.a0, c), curve.mul(a.a0, b.a2, c), c);
    let q = curve.sub(curve.mul(a.a2, b.a1, c), curve.mul(a.a1, b.a2, c), c);
    let w = curve.sub(curve.mul(a.a1, b.a0, c), curve.mul(a.a0, b.a1, c), c);
    curve.sub(curve.square(p, c), curve.mul(q, w, c), c)
}

fn linear_resultant(curve: &Curve, a: Coefficients, b: Coefficients, c: &mut Counters) -> Fp {
    c.resultants += 1;
    let first = curve.mul(b.a2, curve.square(a.a0, c), c);
    let second = curve.mul(b.a1, curve.mul(a.a1, a.a0, c), c);
    let third = curve.mul(b.a0, curve.square(a.a1, c), c);
    curve.add(curve.sub(first, second, c), third, c)
}

fn common_root(curve: &Curve, a: Coefficients, b: Coefficients, c: &mut Counters) -> bool {
    match (a.a2.0 == 0, b.a2.0 == 0) {
        (false, false) => {
            let value = resultant(curve, a, b, c);
            curve.equal(value, Fp(0), c)
        }
        (true, false) => {
            let value = linear_resultant(curve, a, b, c);
            curve.equal(value, Fp(0), c)
        }
        (false, true) => {
            let value = linear_resultant(curve, b, a, c);
            curve.equal(value, Fp(0), c)
        }
        (true, true) => {
            let left = curve.mul(a.a1, b.a0, c);
            let right = curve.mul(a.a0, b.a1, c);
            curve.equal(left, right, c)
        }
    }
}

type Polynomial = [Fp; 5];

fn b_polynomials(
    curve: &Curve,
    target: Affine,
    c: &mut Counters,
) -> (Polynomial, Polynomial, Polynomial) {
    // Table 1 target schedule: 2M+1S+12A.  A^2 and the curve constants are
    // instance setup values; canonicalizing A is part of this per-target code.
    let zero = Fp(0);
    let one = Fp(1);
    let x = target.x;
    let a = curve.add(Fp(curve.a), zero, c);
    let x2 = curve.square(x, c);
    let negative_two_x = curve.neg(curve.double(x, c), c);
    let two_b = curve.double(Fp(curve.b), c);
    let four_b = curve.double(two_b, c);
    let ax = curve.mul(a, x, c);
    let negative_two_ax_four_b = curve.neg(curve.add(curve.double(ax, c), four_b, c), c);
    let b1_one = curve.neg(curve.double(curve.add(x2, a, c), c), c);
    let a_squared = Fp(curve.a * curve.a % curve.p);
    let b0_zero = curve.sub(a_squared, curve.mul(four_b, x, c), c);
    let b2 = [x2, negative_two_x, one, zero, zero];
    let b1 = [negative_two_ax_four_b, b1_one, negative_two_x, zero, zero];
    let b0 = [b0_zero, negative_two_ax_four_b, x2, zero, zero];
    (b2, b1, b0)
}

fn horner_polynomial(
    curve: &Curve,
    a: Coefficients,
    b2: Polynomial,
    b1: Polynomial,
    b0: Polynomial,
    c: &mut Counters,
) -> Polynomial {
    // P=a2*b0-a0*b2, Q=a2*b1-a1*b2, W=a1*b0-a0*b1.
    // Exploit b2's monic leading coefficient: 16M+9A for P/Q/W.
    let mut p = [Fp(0); 3];
    let mut q = [Fp(0); 3];
    let mut w = [Fp(0); 3];
    for i in 0..2 {
        p[i] = curve.sub(curve.mul(a.a2, b0[i], c), curve.mul(a.a0, b2[i], c), c);
        q[i] = curve.sub(curve.mul(a.a2, b1[i], c), curve.mul(a.a1, b2[i], c), c);
    }
    p[2] = curve.sub(curve.mul(a.a2, b0[2], c), a.a0, c);
    q[2] = curve.sub(curve.mul(a.a2, b1[2], c), a.a1, c);
    for i in 0..3 {
        w[i] = curve.sub(curve.mul(a.a1, b0[i], c), curve.mul(a.a0, b1[i], c), c);
    }

    // P^2 uses 3M+3S+4A; QW uses 9M+4A; the final subtraction is 5A.
    let pp = [
        curve.square(p[0], c),
        curve.double(curve.mul(p[0], p[1], c), c),
        curve.add(
            curve.double(curve.mul(p[0], p[2], c), c),
            curve.square(p[1], c),
            c,
        ),
        curve.double(curve.mul(p[1], p[2], c), c),
        curve.square(p[2], c),
    ];
    let qw = [
        curve.mul(q[0], w[0], c),
        curve.add(curve.mul(q[0], w[1], c), curve.mul(q[1], w[0], c), c),
        curve.add(
            curve.add(curve.mul(q[0], w[2], c), curve.mul(q[1], w[1], c), c),
            curve.mul(q[2], w[0], c),
            c,
        ),
        curve.add(curve.mul(q[1], w[2], c), curve.mul(q[2], w[1], c), c),
        curve.mul(q[2], w[2], c),
    ];
    let mut out = [Fp(0); 5];
    for i in 0..5 {
        out[i] = curve.sub(pp[i], qw[i], c);
    }
    out
}

fn linear_horner_polynomial(
    curve: &Curve,
    a: Coefficients,
    b2: Polynomial,
    b1: Polynomial,
    b0: Polynomial,
    c: &mut Counters,
) -> Polynomial {
    // R_lin=b2*a0^2-b1*(a1*a0)+b0*a1^2: exactly 9M+2S+6A.
    let a0_squared = curve.square(a.a0, c);
    let a1_squared = curve.square(a.a1, c);
    let a1a0 = curve.mul(a.a1, a.a0, c);
    let mut out = [Fp(0); 5];
    for i in 0..2 {
        out[i] = curve.add(
            curve.sub(
                curve.mul(b2[i], a0_squared, c),
                curve.mul(b1[i], a1a0, c),
                c,
            ),
            curve.mul(b0[i], a1_squared, c),
            c,
        );
    }
    out[2] = curve.add(
        curve.sub(a0_squared, curve.mul(b1[2], a1a0, c), c),
        curve.mul(b0[2], a1_squared, c),
        c,
    );
    out
}

fn eval_quadratic_or_quartic(
    curve: &Curve,
    polynomial: Polynomial,
    t: Fp,
    degree: usize,
    c: &mut Counters,
) -> Fp {
    let mut value = polynomial[degree];
    for i in (0..degree).rev() {
        value = curve.add(curve.mul(value, t, c), polynomial[i], c);
        c.horner_steps += 1;
    }
    value
}

#[derive(Clone, Copy)]
struct PairRoots {
    affine: [Option<Fp>; 2],
    u: [Fp; 2],
    v: Fp,
}

fn build_pair_table(
    curve: &Curve,
    base: &[Affine],
    projective: bool,
    c: &mut Counters,
) -> Vec<Vec<PairRoots>> {
    let n = base.len();
    let mut table = vec![
        vec![
            PairRoots {
                affine: [None; 2],
                u: [Fp(0); 2],
                v: Fp(0)
            };
            n
        ];
        n
    ];
    for i in 0..n {
        for j in i..n {
            let a = s3(curve, base[i], base[j], c);
            let (u, v) = if i == j {
                // Diagonal doubling is (a0 : -a1); rho_- is infinity.
                ([a.a0, Fp(0)], curve.neg(a.a1, c))
            } else {
                let yy = curve.double(curve.double(curve.mul(base[i].y, base[j].y, c), c), c);
                let numerator = curve.neg(a.a1, c);
                (
                    [curve.sub(numerator, yy, c), curve.add(numerator, yy, c)],
                    curve.double(a.a2, c),
                )
            };
            let affine = if projective {
                [None; 2]
            } else {
                c.i += 1;
                let inverse = Fp(mod_inverse(v.0, curve.p).expect("nonzero pair denominator"));
                [
                    Some(curve.mul(u[0], inverse, c)),
                    if i == j {
                        None
                    } else {
                        Some(curve.mul(u[1], inverse, c))
                    },
                ]
            };
            table[i][j] = PairRoots { affine, u, v };
        }
    }
    table
}

fn target_table(
    curve: &Curve,
    base: &[Affine],
    target: Affine,
    c: &mut Counters,
) -> Vec<[Option<Fp>; 2]> {
    base.iter()
        .map(|&p| {
            let a = s3(curve, p, target, c);
            let (u, v, infinite) = if p.x == target.x {
                let matching_t = usize::from(p.y != target.y);
                let mut u = [Fp(0); 2];
                u[matching_t] = a.a0;
                (u, curve.neg(a.a1, c), 1 - matching_t)
            } else {
                let yy = curve.double(curve.double(curve.mul(p.y, target.y, c), c), c);
                let numerator = curve.neg(a.a1, c);
                (
                    [curve.sub(numerator, yy, c), curve.add(numerator, yy, c)],
                    curve.double(a.a2, c),
                    usize::MAX,
                )
            };
            c.i += 1;
            let inverse = Fp(mod_inverse(v.0, curve.p).expect("nonzero target denominator"));
            let mut roots = [None; 2];
            for t in 0..2 {
                if t != infinite {
                    roots[t] = Some(curve.mul(u[t], inverse, c));
                }
            }
            roots
        })
        .collect()
}

fn witness(
    curve: &Curve,
    base: &[Affine],
    target: Affine,
    i: usize,
    j: usize,
    k: usize,
    s: usize,
    t: usize,
) -> Relation {
    let ps = if s == 0 {
        Some(base[j])
    } else {
        group_neg(curve, Some(base[j]))
    };
    let rt = if t == 0 {
        Some(target)
    } else {
        group_neg(curve, Some(target))
    };
    let u = group_add(curve, Some(base[i]), ps).unwrap();
    let w = group_add(curve, Some(base[k]), rt).unwrap();
    let sigma = if u.y == w.y { 1 } else { -1 };
    let ts = if t == 0 { sigma } else { -sigma };
    let first = ts;
    let second = if s == 0 { ts } else { -ts };
    let third = if t == 0 { -1 } else { 1 };
    if i == j {
        Relation {
            indices: vec![i, i, k],
            signs: vec![first, first, third],
            class: Class::D,
        }
    } else {
        Relation {
            indices: vec![i, j, k],
            signs: vec![first, second, third],
            class: Class::G,
        }
    }
}

fn recover_matches(
    curve: &Curve,
    base: &[Affine],
    target: Affine,
    i: usize,
    j: usize,
    k: usize,
) -> Vec<Relation> {
    let mut out = Vec::new();
    for s in 0..2 {
        for t in 0..2 {
            let ps = if s == 0 {
                Some(base[j])
            } else {
                group_neg(curve, Some(base[j]))
            };
            let rt = if t == 0 {
                Some(target)
            } else {
                group_neg(curve, Some(target))
            };
            let u = group_add(curve, Some(base[i]), ps);
            let w = group_add(curve, Some(base[k]), rt);
            if let (Some(u), Some(w)) = (u, w) {
                if u.x == w.x {
                    out.push(witness(curve, base, target, i, j, k, s, t));
                }
            }
        }
    }
    out
}

fn trivial_relations(curve: &Curve, base: &[Affine], target: Affine) -> Vec<Relation> {
    let mut out = Vec::new();
    for (k, p) in base.iter().enumerate() {
        if p.x == target.x {
            let sign = if p.y == target.y { 1 } else { -1 };
            out.push(Relation {
                indices: vec![k],
                signs: vec![sign],
                class: Class::T,
            });
        }
    }
    // `curve` is part of this helper's signature to keep probe call sites uniform.
    let _ = curve;
    out
}

type TripleTable = BTreeMap<Fp, Vec<(usize, Affine)>>;

fn build_triple_table(curve: &Curve, base: &[Affine], c: &mut Counters) -> TripleTable {
    let mut table = TripleTable::new();
    for (i, &point) in base.iter().enumerate() {
        let double = counted_group_add(curve, Some(point), Some(point), c);
        let triple =
            counted_group_add(curve, double, Some(point), c).expect("prime-order toy group");
        table.entry(triple.x).or_default().push((i, triple));
    }
    table
}

fn triple_relations(table: &TripleTable, target: Affine, counters: &mut Counters) -> Vec<Relation> {
    counters.probes += 1;
    table.get(&target.x).map_or_else(Vec::new, |entries| {
        entries
            .iter()
            .map(|&(i, triple)| {
                let sign = if triple.y == target.y { 1 } else { -1 };
                Relation {
                    indices: vec![i, i, i],
                    signs: vec![sign; 3],
                    class: Class::H,
                }
            })
            .collect()
    })
}

struct TargetJoin {
    low_bits: [u64; 1024],
    entries: BTreeMap<Fp, Vec<(usize, usize)>>,
}

impl TargetJoin {
    fn new() -> Self {
        Self {
            low_bits: [0; 1024],
            entries: BTreeMap::new(),
        }
    }

    fn insert(&mut self, key: Fp, k: usize, t: usize) {
        let bit = (key.0 & 0xffff) as usize;
        self.low_bits[bit / 64] |= 1u64 << (bit % 64);
        self.entries.entry(key).or_default().push((k, t));
    }

    fn might_contain(&self, key: Fp) -> bool {
        let bit = (key.0 & 0xffff) as usize;
        self.low_bits[bit / 64] & (1u64 << (bit % 64)) != 0
    }

    fn get(&self, key: Fp) -> Option<&[(usize, usize)]> {
        self.entries.get(&key).map(Vec::as_slice)
    }

    fn stats(&self) -> MultimapStats {
        MultimapStats {
            multi_entry_keys: self
                .entries
                .values()
                .filter(|entries| entries.len() >= 2)
                .count(),
            max_chain: self.entries.values().map(Vec::len).max().unwrap_or(0),
            ..MultimapStats::default()
        }
    }
}

struct Evaluator<'a> {
    arm: Arm,
    curve: &'a Curve,
    base: &'a [Affine],
    pair_coefficients: Option<Vec<Vec<Coefficients>>>,
    pair_table: Option<Vec<Vec<PairRoots>>>,
    triple_table: TripleTable,
    counters: Counters,
}

impl<'a> Evaluator<'a> {
    fn new(arm: Arm, curve: &'a Curve, base: &'a [Affine]) -> Self {
        let mut counters = Counters::default();
        let pair_coefficients = (arm == Arm::A1).then(|| {
            let n = base.len();
            let mut table = vec![
                vec![
                    Coefficients {
                        a2: Fp(0),
                        a1: Fp(0),
                        a0: Fp(0)
                    };
                    n
                ];
                n
            ];
            for i in 0..n {
                for j in i..n {
                    table[i][j] = s3(curve, base[i], base[j], &mut counters);
                }
            }
            table
        });
        let pair_table = match arm {
            Arm::A2Aff | Arm::A3 => Some(build_pair_table(curve, base, false, &mut counters)),
            Arm::A2Proj => Some(build_pair_table(curve, base, true, &mut counters)),
            _ => None,
        };
        let triple_table = build_triple_table(curve, base, &mut counters);
        Self {
            arm,
            curve,
            base,
            pair_coefficients,
            pair_table,
            triple_table,
            counters,
        }
    }

    fn evaluate(&mut self, target: Affine) -> ArmOutput {
        let before = self.counters;
        let (mut relations, multimap) = match self.arm {
            Arm::A0 => (self.evaluate_a0(target), None),
            Arm::A1 => (self.evaluate_a1(target), None),
            Arm::A2Aff => (self.evaluate_a2(target, false), None),
            Arm::A2Proj => (self.evaluate_a2(target, true), None),
            Arm::A3 => {
                let (relations, stats) = self.evaluate_a3(target);
                (relations, Some(stats))
            }
        };
        relations.extend(triple_relations(
            &self.triple_table,
            target,
            &mut self.counters,
        ));
        relations.extend(trivial_relations(self.curve, self.base, target));
        self.counters.probes += 1;
        let relations = canonical_relations(relations);
        let relation_digest = digest(&relations);
        ArmOutput {
            relations,
            relation_digest,
            counters: self.counters.delta(before),
            multimap,
        }
    }

    fn stream(&self) -> Vec<(usize, usize, usize)> {
        let mut out = Vec::new();
        for i in 0..self.base.len() {
            for j in i..self.base.len() {
                for k in 0..self.base.len() {
                    if (i == j && k != i) || (i < j && k > j) {
                        out.push((i, j, k));
                    }
                }
            }
        }
        out
    }

    fn evaluate_a0(&mut self, target: Affine) -> Vec<Relation> {
        let mut out = Vec::new();
        for (i, j, k) in self.stream() {
            let a = s3(self.curve, self.base[i], self.base[j], &mut self.counters);
            let b = s3(self.curve, self.base[k], target, &mut self.counters);
            if common_root(self.curve, a, b, &mut self.counters) {
                out.extend(recover_matches(self.curve, self.base, target, i, j, k));
            }
        }
        out
    }

    fn evaluate_a1(&mut self, target: Affine) -> Vec<Relation> {
        let mut out = Vec::new();
        let (b2, b1, b0) = b_polynomials(self.curve, target, &mut self.counters);
        for i in 0..self.base.len() {
            for j in i..self.base.len() {
                let a = self.pair_coefficients.as_ref().unwrap()[i][j];
                if i == j {
                    let polynomial =
                        linear_horner_polynomial(self.curve, a, b2, b1, b0, &mut self.counters);
                    for k in 0..self.base.len() {
                        if k == i {
                            continue;
                        }
                        // The quotient remains valid at t=x_R: use 2M+2A+1E
                        // uniformly rather than changing to case (iv).
                        let value = eval_quadratic_or_quartic(
                            self.curve,
                            polynomial,
                            self.base[k].x,
                            2,
                            &mut self.counters,
                        );
                        if self.curve.equal(value, Fp(0), &mut self.counters) {
                            out.extend(recover_matches(self.curve, self.base, target, i, j, k));
                        }
                    }
                } else {
                    let polynomial =
                        horner_polynomial(self.curve, a, b2, b1, b0, &mut self.counters);
                    for k in j + 1..self.base.len() {
                        let value = eval_quadratic_or_quartic(
                            self.curve,
                            polynomial,
                            self.base[k].x,
                            4,
                            &mut self.counters,
                        );
                        if self.curve.equal(value, Fp(0), &mut self.counters) {
                            out.extend(recover_matches(self.curve, self.base, target, i, j, k));
                        }
                    }
                }
            }
        }
        out
    }

    fn evaluate_a2(&mut self, target: Affine, projective: bool) -> Vec<Relation> {
        let tau = target_table(self.curve, self.base, target, &mut self.counters);
        let mut out = Vec::new();
        for (i, j, k) in self.stream() {
            let roots = self.pair_table.as_ref().unwrap()[i][j];
            self.counters.loads += 1;
            for s in 0..2 {
                if i == j && s == 1 {
                    continue;
                } // P_i - P_i = O, represented by the sentinel.
                for t in 0..2 {
                    let Some(tau_x) = tau[k][t] else { continue };
                    self.counters.loads += 1;
                    let matched = if projective {
                        if roots.v.0 == 0 {
                            false
                        } else {
                            let rhs = self.curve.mul(tau_x, roots.v, &mut self.counters);
                            self.curve.equal(roots.u[s], rhs, &mut self.counters)
                        }
                    } else {
                        match roots.affine[s] {
                            Some(rho) => self.curve.equal(rho, tau_x, &mut self.counters),
                            None => false,
                        }
                    };
                    if matched {
                        out.push(witness(self.curve, self.base, target, i, j, k, s, t));
                    }
                }
            }
        }
        out
    }

    fn evaluate_a3(&mut self, target: Affine) -> (Vec<Relation>, MultimapStats) {
        let tau = target_table(self.curve, self.base, target, &mut self.counters);
        let mut join = TargetJoin::new();
        for (k, entries) in tau.iter().enumerate() {
            for t in 0..2 {
                if let Some(x) = entries[t] {
                    join.insert(x, k, t);
                }
            }
        }
        let mut stats = join.stats();
        let mut out = Vec::new();
        for i in 0..self.base.len() {
            for j in i..self.base.len() {
                let roots = self.pair_table.as_ref().unwrap()[i][j];
                self.counters.loads += 1;
                for s in 0..2 {
                    if i == j && s == 1 {
                        continue;
                    }
                    self.counters.probes += 1;
                    let Some(rho) = roots.affine[s] else { continue };
                    if join.might_contain(rho) {
                        stats.low_bit_hits += 1;
                    }
                    let Some(candidates) = join.get(rho) else {
                        if join.might_contain(rho) {
                            stats.low_bit_false_hits += 1;
                        }
                        continue;
                    };
                    stats.full_key_hits += 1;
                    stats.entries_processed += candidates.len() as u64;
                    for &(k, t) in candidates {
                        self.counters.loads += 1;
                        let in_stream = if i == j { k != i } else { k > j };
                        if in_stream {
                            // The full-value map lookup already resolved low-bit collisions.
                            self.counters.e += 1;
                            out.push(witness(self.curve, self.base, target, i, j, k, s, t));
                        }
                    }
                }
            }
        }
        (out, stats)
    }
}

#[derive(Clone, Debug)]
struct OracleOutput {
    relations: Vec<Relation>,
    raw_combinations: usize,
}

/// Exhaustive raw sign/index oracle: 8*C(n,3) + 8*n*(n-1) + 8*n
/// combinations, canonicalized to G/D/H/T coefficient vectors.
fn exhaustive_oracle(curve: &Curve, base: &[Affine], target: Affine) -> OracleOutput {
    let mut out = trivial_relations(curve, base, target);
    let mut raw_combinations = 0;
    for i in 0..base.len() {
        for j in i + 1..base.len() {
            for k in j + 1..base.len() {
                for mask in 0..8 {
                    raw_combinations += 1;
                    let signs = [
                        if mask & 1 == 0 { 1 } else { -1 },
                        if mask & 2 == 0 { 1 } else { -1 },
                        if mask & 4 == 0 { 1 } else { -1 },
                    ];
                    let mut sum = None;
                    for (index, sign) in [i, j, k].into_iter().zip(signs) {
                        let p = Some(base[index]);
                        sum =
                            group_add(curve, sum, if sign == 1 { p } else { group_neg(curve, p) });
                    }
                    if sum == Some(target) {
                        out.push(Relation {
                            indices: vec![i, j, k],
                            signs: signs.to_vec(),
                            class: Class::G,
                        });
                    }
                }
            }
        }
    }
    for i in 0..base.len() {
        for k in 0..base.len() {
            if i == k {
                continue;
            }
            for mask in 0..8 {
                raw_combinations += 1;
                let signs = [
                    if mask & 1 == 0 { 1 } else { -1 },
                    if mask & 2 == 0 { 1 } else { -1 },
                    if mask & 4 == 0 { 1 } else { -1 },
                ];
                let p = if signs[0] == 1 {
                    Some(base[i])
                } else {
                    group_neg(curve, Some(base[i]))
                };
                let p_second = if signs[1] == 1 {
                    Some(base[i])
                } else {
                    group_neg(curve, Some(base[i]))
                };
                let q = if signs[2] == 1 {
                    Some(base[k])
                } else {
                    group_neg(curve, Some(base[k]))
                };
                if group_add(curve, group_add(curve, p, p_second), q) == Some(target) {
                    out.push(Relation {
                        indices: vec![i, i, k],
                        signs: signs.to_vec(),
                        class: Class::D,
                    });
                }
            }
        }
    }
    for i in 0..base.len() {
        for mask in 0..8 {
            raw_combinations += 1;
            let signs = [
                if mask & 1 == 0 { 1 } else { -1 },
                if mask & 2 == 0 { 1 } else { -1 },
                if mask & 4 == 0 { 1 } else { -1 },
            ];
            let mut sum = None;
            for sign in signs {
                let point = if sign == 1 {
                    Some(base[i])
                } else {
                    group_neg(curve, Some(base[i]))
                };
                sum = group_add(curve, sum, point);
            }
            if sum == Some(target) {
                out.push(Relation {
                    indices: vec![i, i, i],
                    signs: signs.to_vec(),
                    class: Class::H,
                });
            }
        }
    }
    OracleOutput {
        relations: canonical_relations(out),
        raw_combinations,
    }
}

fn source_blake3() -> String {
    blake3::hash(include_bytes!("optimized_pdp_evaluator_experiment.rs"))
        .to_hex()
        .to_string()
}

fn instance_digest(curve: &Curve, base: &[Affine]) -> String {
    let encoded = serde_json::to_vec(&(curve, base)).expect("instance serialization");
    blake3::hash(&encoded).to_hex().to_string()
}

fn run(
    curve: &Curve,
    base: &[Affine],
    targets: &[Target],
) -> Result<Vec<ReplayRecord>, ExperimentError> {
    let mut evaluators: BTreeMap<Arm, Evaluator<'_>> = ARMS
        .into_iter()
        .map(|arm| (arm, Evaluator::new(arm, curve, base)))
        .collect();
    let setup_counters = evaluators
        .iter()
        .map(|(&arm, evaluator)| (arm, evaluator.counters))
        .collect();
    let metadata = Metadata {
        format: "optimized-pdp-evaluator-smoke-v1".into(),
        scope: "deterministic toy correctness only; no performance or frozen-instance claim".into(),
        seed: hex::encode(SEED),
        prng: "chacha20; blake3 derive_key experiment-seeds/v2/{targets,planted}/toy/0".into(),
        backend: "oracle_u64; canonical u64 residues; u128 products modulo p".into(),
        oracle_code_path: "suite/examples/optimized_pdp_evaluator_experiment.rs::exhaustive_oracle"
            .into(),
        oracle_code_blake3: source_blake3(),
        instance_digest: instance_digest(curve, base),
        protocol_status: "smoke-v1; all PROTOCOL_V2 section 11 pre-freeze gates BLOCKED".into(),
        curve: curve.clone(),
        factor_base: base.to_vec(),
        setup_counters,
    };
    let mut records = vec![ReplayRecord::Metadata(metadata)];
    let mut summary = Summary::default();
    summary.all_byte_exact = true;
    summary.all_oracle_exact = true;
    summary.all_verified = true;
    summary.all_planted_recalled = true;
    let mut seen_targets = BTreeSet::new();

    for (target_index, target) in targets.iter().enumerate() {
        require(
            curve.contains(target.point),
            format!("target {target_index} is not on the curve"),
        )?;
        let oracle = exhaustive_oracle(curve, base, target.point);
        let oracle_digest = digest(&oracle.relations);
        let mut outputs = BTreeMap::new();
        let mut byte_exact = true;
        let mut all_verified = true;
        for arm in ARMS {
            let output = evaluators.get_mut(&arm).unwrap().evaluate(target.point);
            if output.relations != oracle.relations {
                return Err(ExperimentError(format!(
                    "arm {arm:?} target {target_index} differs from oracle: expected {:?}, got {:?}",
                    oracle.relations,
                    output.relations
                )));
            }
            byte_exact &= output.relations == oracle.relations;
            all_verified &= output
                .relations
                .iter()
                .all(|r| independent_verify(curve, base, target.point, r));
            outputs.insert(arm, output);
        }
        let planted_recalled = if target.origin.planted_class().is_some() {
            let witness = target.planted_witness.as_ref().ok_or_else(|| {
                ExperimentError(format!("planted target {target_index} has no witness"))
            })?;
            let recalled = outputs
                .values()
                .all(|output| output.relations.contains(witness));
            summary.all_planted_recalled &= recalled;
            Some(recalled)
        } else {
            require(
                target.planted_witness.is_none(),
                "natural target unexpectedly has a planted witness",
            )?;
            None
        };
        let planting_collision = !seen_targets.insert(target.point);
        summary.planting_collisions += usize::from(planting_collision);
        summary.targets += 1;
        match target.origin {
            Origin::Natural => summary.natural += 1,
            Origin::PlantedG => summary.planted_g += 1,
            Origin::PlantedD => summary.planted_d += 1,
            Origin::PlantedH => summary.planted_h += 1,
            Origin::PlantedT => summary.planted_t += 1,
        }
        summary.all_byte_exact &= byte_exact;
        summary.all_oracle_exact &= outputs
            .values()
            .all(|output| output.relation_digest == oracle_digest);
        summary.all_verified &= all_verified;
        records.push(ReplayRecord::Target(TargetRecord {
            target_index,
            target: target.point,
            origin: target.origin,
            planted_witness: target.planted_witness.clone(),
            planted_recalled,
            planting_collision,
            oracle_digest,
            oracle_raw_combinations: oracle.raw_combinations,
            oracle_canonical_relations: oracle.relations.len(),
            byte_exact,
            all_verified,
            arms: outputs,
        }));
    }
    require(
        summary.all_byte_exact,
        "evaluator relation multiset differs from exhaustive oracle",
    )?;
    require(
        summary.all_oracle_exact,
        "evaluator relation digest differs from exhaustive oracle",
    )?;
    require(
        summary.all_verified,
        "independent relation verification failed",
    )?;
    require(
        summary.all_planted_recalled,
        "a planted G/D/H/T control was not recalled",
    )?;
    records.push(ReplayRecord::Summary(summary));
    Ok(records)
}

fn emit_jsonl(records: &[ReplayRecord], mut writer: impl Write) -> Result<(), Box<dyn Error>> {
    for record in records {
        serde_json::to_writer(&mut writer, record)?;
        writer.write_all(b"\n")?;
    }
    Ok(())
}

fn replay(path: &Path) -> Result<String, Box<dyn Error>> {
    let bytes = fs::read(path)?;
    let text = std::str::from_utf8(&bytes)?;
    let mut records = Vec::new();
    for (line_number, line) in text.lines().enumerate() {
        require(
            !line.trim().is_empty(),
            format!("empty replay line {}", line_number + 1),
        )?;
        records.push(serde_json::from_str::<ReplayRecord>(line)?);
    }
    require(records.len() >= 2, "replay needs metadata and summary")?;
    let Some(ReplayRecord::Metadata(metadata)) = records.first() else {
        return Err(ExperimentError("missing leading metadata record".into()).into());
    };
    require(
        metadata.format == "optimized-pdp-evaluator-smoke-v1",
        "unsupported replay format; section 11 certificates are not smoke-v1",
    )?;
    require(
        metadata.seed == hex::encode(SEED),
        "replay seed differs from this toy experiment",
    )?;
    require(
        metadata.prng.starts_with("chacha20;"),
        "unsupported replay PRNG",
    )?;
    require(
        metadata.backend == "oracle_u64; canonical u64 residues; u128 products modulo p",
        "unsupported or unstated replay backend",
    )?;
    require(
        metadata.oracle_code_blake3 == source_blake3(),
        "replay oracle source differs from this executable",
    )?;
    require(
        metadata.instance_digest == instance_digest(&metadata.curve, &metadata.factor_base),
        "replay instance digest mismatch",
    )?;
    require(
        metadata.protocol_status.contains("BLOCKED"),
        "smoke replay must keep section 11 gates blocked",
    )?;
    require(
        matches!(records.last(), Some(ReplayRecord::Summary(_))),
        "missing trailing summary",
    )?;
    let targets = records[1..records.len() - 1]
        .iter()
        .enumerate()
        .map(|(index, record)| {
            let ReplayRecord::Target(target) = record else {
                return Err(ExperimentError(
                    "metadata or summary inside target records".into(),
                ));
            };
            require(
                target.target_index == index,
                "non-contiguous target indices",
            )?;
            Ok(Target {
                point: target.target,
                origin: target.origin,
                planted_witness: target.planted_witness.clone(),
            })
        })
        .collect::<Result<Vec<_>, ExperimentError>>()?;
    let expected = run(&metadata.curve, &metadata.factor_base, &targets)?;
    require(
        expected == records,
        "replay records differ from deterministic recomputation",
    )?;
    Ok(blake3::hash(&bytes).to_hex().to_string())
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = env::args().skip(1).collect();
    match args.as_slice() {
        [] => {
            let curve = toy_curve();
            let base = factor_base(&curve, FACTOR_BASE_LEN);
            let targets = deterministic_targets(&curve, &base, NATURAL_TARGETS, PLANTED_PER_CLASS);
            let records = run(&curve, &base, &targets)?;
            emit_jsonl(&records, io::stdout().lock())?;
        }
        [flag, path] if flag == "--output" => {
            let curve = toy_curve();
            let base = factor_base(&curve, FACTOR_BASE_LEN);
            let targets = deterministic_targets(&curve, &base, NATURAL_TARGETS, PLANTED_PER_CLASS);
            let records = run(&curve, &base, &targets)?;
            emit_jsonl(&records, fs::File::create(path)?)?;
        }
        [command, path] if command == "replay" => {
            let digest = replay(Path::new(path))?;
            println!("PASS {digest}");
        }
        _ => {
            eprintln!("usage: optimized_pdp_evaluator_experiment [--output FILE | replay FILE]");
            std::process::exit(2);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> (Curve, Vec<Affine>, Vec<Target>) {
        let curve = toy_curve();
        let base = factor_base(&curve, FACTOR_BASE_LEN);
        let targets = deterministic_targets(&curve, &base, 8, 2);
        (curve, base, targets)
    }

    #[test]
    fn all_arms_are_byte_exact_against_exhaustive_oracle() {
        let (curve, base, targets) = fixture();
        let records = run(&curve, &base, &targets).unwrap();
        for record in records {
            if let ReplayRecord::Target(target) = record {
                let reference = target.arms[&Arm::A0].relations.clone();
                assert_eq!(
                    relation_bytes(&reference),
                    relation_bytes(&target.arms[&Arm::A1].relations)
                );
                assert_eq!(
                    relation_bytes(&reference),
                    relation_bytes(&target.arms[&Arm::A2Aff].relations)
                );
                assert_eq!(
                    relation_bytes(&reference),
                    relation_bytes(&target.arms[&Arm::A2Proj].relations)
                );
                assert_eq!(
                    relation_bytes(&reference),
                    relation_bytes(&target.arms[&Arm::A3].relations)
                );
            }
        }
    }

    #[test]
    fn planted_g_d_h_t_controls_have_full_recall() {
        let (curve, base, targets) = fixture();
        let records = run(&curve, &base, &targets).unwrap();
        let mut seen = BTreeSet::new();
        for record in records {
            if let ReplayRecord::Target(target) = record {
                if let Some(class) = target.origin.planted_class() {
                    seen.insert(class);
                    for output in target.arms.values() {
                        assert!(output.relations.iter().any(|r| r.class == class));
                    }
                }
            }
        }
        assert_eq!(
            seen,
            BTreeSet::from([Class::G, Class::D, Class::H, Class::T])
        );
    }

    #[test]
    fn arbitrary_coordinate_targets_pass_independent_verification() {
        let (curve, base, _) = fixture();
        // Include arbitrary non-planted scalar multiples, including targets that
        // coincide with factor-base x coordinates and exercise degree drops.
        for scalar in 1..curve.order {
            let target = group_mul(&curve, scalar, Some(base[0])).unwrap();
            let records = run(
                &curve,
                &base,
                &[Target {
                    point: target,
                    origin: Origin::Natural,
                    planted_witness: None,
                }],
            )
            .unwrap();
            let ReplayRecord::Target(record) = &records[1] else {
                panic!()
            };
            assert!(record.all_verified);
            assert!(record.byte_exact);
        }
    }

    #[test]
    fn degree_drop_and_double_match_paths_match_reference_resultant() {
        let (curve, base, _) = fixture();
        let mut c = Counters::default();
        for &p in &base[..5] {
            for &q in &base[..5] {
                for &r in &base[..5] {
                    let a = s3(&curve, p, q, &mut c);
                    let b = s3(&curve, r, p, &mut c);
                    let actual = common_root(&curve, a, b, &mut c);
                    let reference = if a.a2.0 == 0 && b.a2.0 == 0 {
                        curve.mul(a.a1, b.a0, &mut c) == curve.mul(a.a0, b.a1, &mut c)
                    } else {
                        resultant(&curve, a, b, &mut c).0 == 0
                    };
                    assert_eq!(actual, reference);
                }
            }
        }
    }

    #[test]
    fn horner_polynomials_match_case_wise_resultants() {
        let (curve, base, _) = fixture();
        let target = base[0];
        let mut c = Counters::default();
        let (b2, b1, b0) = b_polynomials(&curve, target, &mut c);
        for i in 0..5 {
            for j in i..5 {
                let a = s3(&curve, base[i], base[j], &mut c);
                let polynomial = if i == j {
                    linear_horner_polynomial(&curve, a, b2, b1, b0, &mut c)
                } else {
                    horner_polynomial(&curve, a, b2, b1, b0, &mut c)
                };
                for k in 0..5 {
                    if (i == j && k == i) || (i < j && k <= j) {
                        continue;
                    }
                    let b = s3(&curve, base[k], target, &mut c);
                    assert_eq!(
                        eval_quadratic_or_quartic(&curve, b2, base[k].x, 2, &mut c),
                        b.a2
                    );
                    assert_eq!(
                        eval_quadratic_or_quartic(&curve, b1, base[k].x, 2, &mut c),
                        b.a1
                    );
                    assert_eq!(
                        eval_quadratic_or_quartic(&curve, b0, base[k].x, 2, &mut c),
                        b.a0
                    );
                    let expected = match (a.a2.0 == 0, b.a2.0 == 0) {
                        (false, false) => resultant(&curve, a, b, &mut c),
                        (true, false) => linear_resultant(&curve, a, b, &mut c),
                        (false, true) => {
                            curve.mul(a.a2, linear_resultant(&curve, b, a, &mut c), &mut c)
                        }
                        (true, true) => curve.mul(
                            a.a1,
                            curve.sub(
                                curve.mul(a.a1, b.a0, &mut c),
                                curve.mul(a.a0, b.a1, &mut c),
                                &mut c,
                            ),
                            &mut c,
                        ),
                    };
                    let degree = if i == j { 2 } else { 4 };
                    let actual =
                        eval_quadratic_or_quartic(&curve, polynomial, base[k].x, degree, &mut c);
                    assert_eq!(actual, expected, "i={i} j={j} k={k}");
                }
            }
        }
    }

    #[test]
    fn counters_and_outputs_are_deterministic() {
        let (curve, base, targets) = fixture();
        let first = run(&curve, &base, &targets).unwrap();
        let second = run(&curve, &base, &targets).unwrap();
        assert_eq!(
            serde_json::to_string(&first).unwrap(),
            serde_json::to_string(&second).unwrap()
        );
        let ReplayRecord::Target(record) = &first[1] else {
            panic!()
        };
        assert!(record.arms[&Arm::A0].counters.resultants > 0);
        assert!(record.arms[&Arm::A1].counters.horner_steps > 0);
        assert!(record.arms[&Arm::A2Aff].counters.e > 0);
        assert!(record.arms[&Arm::A3].counters.probes > 1);
    }

    #[test]
    fn cancellation_and_all_equal_raw_vectors_canonicalize_to_h_or_t() {
        let cancelled = Relation {
            indices: vec![2, 2, 5],
            signs: vec![1, -1, -1],
            class: Class::D,
        };
        let mixed_all_equal = Relation {
            indices: vec![3, 3, 3],
            signs: vec![1, 1, -1],
            class: Class::H,
        };
        let triple = Relation {
            indices: vec![4, 4, 4],
            signs: vec![-1, -1, -1],
            class: Class::T,
        };
        assert_eq!(
            canonical_relations(vec![cancelled, mixed_all_equal, triple]),
            vec![
                Relation {
                    indices: vec![3],
                    signs: vec![1],
                    class: Class::T
                },
                Relation {
                    indices: vec![4, 4, 4],
                    signs: vec![-1; 3],
                    class: Class::H
                },
                Relation {
                    indices: vec![5],
                    signs: vec![-1],
                    class: Class::T
                },
            ]
        );
    }

    #[test]
    fn root_labels_and_diagonal_projective_entries_match_group_law() {
        let (curve, base, _) = fixture();
        let mut counters = Counters::default();
        let table = build_pair_table(&curve, &base, false, &mut counters);
        let mut projective_counters = Counters::default();
        let projective = build_pair_table(&curve, &base, true, &mut projective_counters);
        assert_eq!(projective_counters.i, 0);
        for i in 0..base.len() {
            for j in i..base.len() {
                let roots = table[i][j];
                for (s, sign) in [1, -1].into_iter().enumerate() {
                    let expected = group_add(
                        &curve,
                        Some(base[i]),
                        if sign == 1 {
                            Some(base[j])
                        } else {
                            group_neg(&curve, Some(base[j]))
                        },
                    )
                    .map(|point| point.x);
                    assert_eq!(roots.affine[s], expected);
                    if let Some(x) = expected {
                        assert_ne!(roots.v, Fp(0));
                        assert_eq!(roots.u[s], curve.mul(x, roots.v, &mut counters));
                        assert_eq!(projective[i][j].u[s], roots.u[s]);
                        assert_eq!(projective[i][j].v, roots.v);
                    }
                }
            }
        }
    }

    #[test]
    fn singular_target_tables_skip_infinity_and_keep_doubling() {
        let (curve, base, _) = fixture();
        let mut counters = Counters::default();
        for (eta, target) in [(1, base[0]), (-1, neg_point(&curve, base[0]))] {
            let table = target_table(&curve, &base, target, &mut counters);
            let matching_t = if eta == 1 { 0 } else { 1 };
            let cancelling_t = 1 - matching_t;
            assert_eq!(table[0][cancelling_t], None);
            assert_eq!(
                table[0][matching_t],
                group_mul(&curve, 2, Some(target)).map(|p| p.x)
            );
            let records = run(
                &curve,
                &base,
                &[Target {
                    point: target,
                    origin: Origin::PlantedT,
                    planted_witness: Some(Relation {
                        indices: vec![0],
                        signs: vec![eta],
                        class: Class::T,
                    }),
                }],
            )
            .unwrap();
            let ReplayRecord::Target(record) = &records[1] else {
                panic!()
            };
            assert!(record.byte_exact && record.all_verified);
        }
    }

    #[test]
    fn multimap_returns_every_collision_and_resolves_low_bit_false_hits() {
        let mut join = TargetJoin::new();
        join.insert(Fp(7), 2, 0);
        join.insert(Fp(7), 5, 1);
        join.insert(Fp(7 + (1 << 16)), 9, 0);
        assert_eq!(join.get(Fp(7)), Some(&[(2, 0), (5, 1)][..]));
        assert_eq!(join.get(Fp(7 + (1 << 16))), Some(&[(9, 0)][..]));
        assert_eq!(join.get(Fp(8 + (1 << 16))), None);
    }

    #[test]
    fn s3_and_resultant_counters_use_raw_units() {
        let (curve, base, _) = fixture();
        let mut counters = Counters::default();
        let a = s3(&curve, base[0], base[1], &mut counters);
        assert_eq!((counters.m, counters.s, counters.a), (3, 2, 8));
        let b = s3(&curve, base[2], base[3], &mut counters);
        let before = counters;
        let _ = resultant(&curve, a, b, &mut counters);
        let delta = counters.delta(before);
        assert_eq!((delta.m, delta.s, delta.a, delta.resultants), (7, 1, 4, 1));
    }

    #[test]
    fn a1_non_horner_counts_reconcile_table_one() {
        let (curve, base, _) = fixture();
        let records = run(
            &curve,
            &base,
            &[Target {
                point: base[0],
                origin: Origin::Natural,
                planted_witness: None,
            }],
        )
        .unwrap();
        let ReplayRecord::Metadata(metadata) = &records[0] else {
            panic!()
        };
        assert_eq!(
            metadata.setup_counters[&Arm::A1],
            Counters {
                m: 282,
                s: 192,
                i: 24,
                a: 804,
                ..Counters::default()
            }
        );
        let ReplayRecord::Target(record) = &records[1] else {
            panic!()
        };
        let counters = record.arms[&Arm::A1].counters;
        assert_eq!(counters.horner_steps, 1144);
        assert_eq!(counters.e, 352);
        assert_eq!(counters.m - counters.horner_steps, 1958);
        assert_eq!(counters.s, 223);
        assert_eq!(counters.a - counters.horner_steps, 1536);
        assert_eq!((counters.m, counters.a), (3102, 2680));

        let mut c = Counters::default();
        let before = c;
        let (b2, b1, b0) = b_polynomials(&curve, base[0], &mut c);
        let delta = c.delta(before);
        assert_eq!((delta.m, delta.s, delta.a), (2, 1, 12));
        let a = s3(&curve, base[0], base[1], &mut c);
        let before = c;
        let _ = horner_polynomial(&curve, a, b2, b1, b0, &mut c);
        let delta = c.delta(before);
        assert_eq!((delta.m, delta.s, delta.a), (28, 3, 22));
        let diagonal = s3(&curve, base[0], base[0], &mut c);
        let before = c;
        let _ = linear_horner_polynomial(&curve, diagonal, b2, b1, b0, &mut c);
        let delta = c.delta(before);
        assert_eq!((delta.m, delta.s, delta.a), (9, 2, 6));
    }

    #[test]
    fn projective_pair_setup_has_no_inversions_and_target_tables_count_additions() {
        let (curve, base, _) = fixture();
        let mut projective = Counters::default();
        let table = build_pair_table(&curve, &base, true, &mut projective);
        assert_eq!(projective.i, 0);
        assert!(projective.a > 0);
        assert_eq!(table.len(), base.len());

        let mut target_counters = Counters::default();
        let target = group_mul(&curve, 7, Some(base[0])).unwrap();
        let tau = target_table(&curve, &base, target, &mut target_counters);
        assert_eq!(target_counters.i, base.len() as u64);
        assert!(target_counters.a >= 8 * base.len() as u64);
        for (k, entries) in tau.iter().enumerate() {
            for (t, sign) in [1, -1].into_iter().enumerate() {
                let expected = group_add(
                    &curve,
                    Some(base[k]),
                    if sign == 1 {
                        Some(target)
                    } else {
                        group_neg(&curve, Some(target))
                    },
                )
                .map(|point| point.x);
                assert_eq!(entries[t], expected);
            }
        }

        let records = run(&curve, &base, &[]).unwrap();
        let ReplayRecord::Metadata(metadata) = &records[0] else {
            panic!()
        };
        let h_setup = metadata.setup_counters[&Arm::A0];
        assert_eq!(
            (h_setup.m, h_setup.s, h_setup.i, h_setup.a),
            (48, 36, 24, 180)
        );
        assert_eq!(metadata.setup_counters[&Arm::A2Proj].i, h_setup.i);
        for arm in ARMS {
            assert!(metadata.setup_counters[&arm].a >= h_setup.a);
        }
    }

    #[test]
    fn multimap_and_oracle_statistics_are_recorded() {
        let mut join = TargetJoin::new();
        join.insert(Fp(7), 2, 0);
        join.insert(Fp(7), 5, 1);
        join.insert(Fp(7 + (1 << 16)), 9, 0);
        let stats = join.stats();
        assert_eq!((stats.multi_entry_keys, stats.max_chain), (1, 2));
        assert!(join.might_contain(Fp(7 + 2 * (1 << 16))));
        assert_eq!(join.get(Fp(7 + 2 * (1 << 16))), None);

        let (curve, base, _) = fixture();
        let targets = deterministic_targets(&curve, &base, NATURAL_TARGETS, PLANTED_PER_CLASS);
        let records = run(&curve, &base, &targets).unwrap();
        let mut saw_multi_entry_key = false;
        let mut saw_collision = false;
        for record in records {
            if let ReplayRecord::Target(record) = record {
                assert_eq!(record.oracle_raw_combinations, 2912);
                assert_eq!(
                    record.oracle_canonical_relations,
                    record.arms[&Arm::A0].relations.len()
                );
                let stats = record.arms[&Arm::A3].multimap.as_ref().unwrap();
                saw_multi_entry_key |= stats.multi_entry_keys > 0;
                assert!(stats.entries_processed >= stats.full_key_hits);
                assert_eq!(stats.max_chain >= 2, stats.multi_entry_keys > 0);
                saw_collision |= record.planting_collision;
                if let Some(witness) = &record.planted_witness {
                    let mut sorted_indices = witness.indices.clone();
                    sorted_indices.sort();
                    assert_eq!(witness.indices, sorted_indices);
                    assert_eq!(record.planted_recalled, Some(true));
                    assert!(record
                        .arms
                        .values()
                        .all(|output| output.relations.contains(witness)));
                }
            }
        }
        assert!(saw_multi_entry_key);
        assert!(saw_collision);
    }

    #[test]
    fn nonzero_a_non_cm_instances_match_oracle_and_recall_exact_witnesses() {
        for (instance, curve) in nonzero_a_non_cm_curves().into_iter().enumerate() {
            assert_ne!(curve.a, 0);
            let b_residue = mod_pow(curve.b, (curve.p - 1) / 2, curve.p) == 1;
            assert_eq!(b_residue, instance == 0);
            let discriminant = (4 * curve.a.pow(3) + 27 * curve.b.pow(2)) % curve.p;
            let j = 1728 * 4 * curve.a.pow(3) % curve.p
                * mod_inverse(discriminant, curve.p).unwrap()
                % curve.p;
            const CM_J: [i128; 13] = [
                0,
                54000,
                1728,
                287496,
                8000,
                16581375,
                -3375,
                -884736,
                -32768,
                -884736000,
                -12288000,
                147197952000,
                -262537412640768000,
            ];
            assert!(CM_J
                .iter()
                .all(|cm| cm.rem_euclid(curve.p as i128) != j as i128));
            let base = factor_base(&curve, FACTOR_BASE_LEN);
            let targets = deterministic_targets(&curve, &base, 4, 1);
            let records = run(&curve, &base, &targets).unwrap();
            let ReplayRecord::Summary(summary) = records.last().unwrap() else {
                panic!()
            };
            assert!(summary.all_byte_exact && summary.all_oracle_exact && summary.all_verified);
            assert!(summary.all_planted_recalled);
            assert_eq!(summary.targets, 8);
        }
    }

    #[test]
    fn smoke_metadata_binds_backend_instance_and_blocked_gate_status() {
        let (curve, base, targets) = fixture();
        let records = run(&curve, &base, &targets).unwrap();
        let ReplayRecord::Metadata(metadata) = &records[0] else {
            panic!()
        };
        assert_eq!(metadata.format, "optimized-pdp-evaluator-smoke-v1");
        assert!(metadata.backend.starts_with("oracle_u64"));
        assert_eq!(metadata.oracle_code_blake3, source_blake3());
        assert_eq!(metadata.instance_digest, instance_digest(&curve, &base));
        assert!(metadata.protocol_status.contains("BLOCKED"));
    }

    #[test]
    fn jsonl_replay_roundtrip_and_tamper_detection() {
        let (curve, base, targets) = fixture();
        let records = run(&curve, &base, &targets).unwrap();
        let path =
            env::temp_dir().join(format!("optimized-pdp-replay-{}.jsonl", std::process::id()));
        emit_jsonl(&records, fs::File::create(&path).unwrap()).unwrap();
        let first = replay(&path).unwrap();
        let second = replay(&path).unwrap();
        assert_eq!(first, second);
        let original = fs::read_to_string(&path).unwrap();
        fs::write(
            &path,
            original.replacen("\"byte_exact\":true", "\"byte_exact\":false", 1),
        )
        .unwrap();
        assert!(replay(&path).is_err());
        fs::remove_file(path).unwrap();
    }
}
