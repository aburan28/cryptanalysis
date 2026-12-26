//! Exact rank-one global-lift construction with an explicit quadratic-Chabauty admission boundary.

use std::collections::HashSet;

use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Zero};
use serde::{Deserialize, Serialize};

const RANK_CERTIFICATE: &str = "LMFDB:37.a1";
const RANK_CERTIFICATE_URL: &str = "https://www.lmfdb.org/EllipticCurve/Q/37/a/1";
const QC_BLOCKER: &str = "actual quadratic Chabauty is unavailable: no genuine global p-adic height with finite-place local terms and no normalized second-kind Coleman integral is implemented; real canonical heights, formal sigma stubs, free Hensel gauges, and construction-scalar enumeration are not substitutes";

#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct QuadraticChabautyConfig {
    pub schema: String,
    pub protocol: String,
    pub rank_certificate: String,
    pub global_a: String,
    pub global_b: String,
    pub global_generator: [String; 2],
    pub modulus: u64,
    pub source_order: u64,
    pub source_a: u64,
    pub source_b: u64,
    pub source_generator: [u64; 2],
    pub global_multiple_bound: u64,
    pub padic_precision: u32,
}

#[derive(Clone, Debug, Default, Deserialize, Eq, PartialEq, Serialize)]
pub struct QuadraticChabautyWork {
    pub setup_checks: u64,
    pub global_group_ops: u64,
    pub global_curve_checks: u64,
    pub coordinate_reductions: u64,
    pub source_group_ops: u64,
    pub source_curve_checks: u64,
    pub replay_group_ops: u64,
    pub total_charged_ops: u64,
}

impl QuadraticChabautyWork {
    fn charged_ops(&self) -> u64 {
        self.setup_checks
            + self.global_group_ops
            + self.global_curve_checks
            + self.coordinate_reductions
            + self.source_group_ops
            + self.source_curve_checks
            + self.replay_group_ops
    }

    fn finalize(&mut self) {
        self.total_charged_ops = self.charged_ops();
    }
}

#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct GlobalLiftRow {
    pub target: [u64; 2],
    pub lifted_target: [String; 2],
    pub construction_coefficient: String,
    pub global_relation_certified: bool,
    pub reduction_certified: bool,
    pub modular_relation_certified: bool,
    pub quadratic_chabauty_status: String,
    pub quadratic_chabauty_candidates: Vec<String>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct QuadraticChabautyReport {
    pub schema: String,
    pub protocol: String,
    pub rank_certificate: String,
    pub rank_certificate_url: String,
    pub certified_mordell_weil_rank: u32,
    pub certified_rational_torsion_order: u32,
    pub global_a: String,
    pub global_b: String,
    pub global_generator: [String; 2],
    pub modulus: u64,
    pub source_order: u64,
    pub source_a: u64,
    pub source_b: u64,
    pub source_generator: [u64; 2],
    pub global_multiple_bound: u64,
    pub padic_precision: u32,
    pub model_transformation_verified: bool,
    pub source_point_count: u64,
    pub source_order_prime: bool,
    pub generator_order: u64,
    pub generator_known_log: u64,
    pub trace_of_frobenius: i64,
    pub good_ordinary_reduction: bool,
    pub coordinate_input_only: bool,
    pub construction_method: String,
    pub targets_evaluated: usize,
    pub certified_global_lifts: usize,
    pub certified_modular_relations: usize,
    pub quadratic_chabauty_status: String,
    pub quadratic_chabauty_candidates: usize,
    pub quadratic_chabauty_recoveries: usize,
    pub quadratic_chabauty_blocker: String,
    pub targets: Vec<GlobalLiftRow>,
    pub work: QuadraticChabautyWork,
    pub scope: String,
}

#[derive(Clone, Debug, Serialize)]
pub struct QuadraticChabautyReplayReport {
    pub schema: String,
    pub coordinate_input_only: bool,
    pub targets_replayed: usize,
    pub global_relations_replayed: usize,
    pub modular_relations_replayed: usize,
    pub all_replayed: bool,
    pub quadratic_chabauty_recoveries_accepted: usize,
    pub scope: String,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum RationalPoint {
    Infinity,
    Affine(BigRational, BigRational),
}

impl RationalPoint {
    fn affine(x: BigRational, y: BigRational) -> Self {
        Self::Affine(x, y)
    }

    fn serialize(&self) -> Result<[String; 2], String> {
        match self {
            Self::Affine(x, y) => Ok([x.to_string(), y.to_string()]),
            Self::Infinity => Err("infinity is not an affine global target".into()),
        }
    }

    fn parse(coordinates: &[String; 2]) -> Result<Self, String> {
        let x = coordinates[0]
            .parse::<BigRational>()
            .map_err(|e| format!("invalid rational x coordinate: {e}"))?;
        let y = coordinates[1]
            .parse::<BigRational>()
            .map_err(|e| format!("invalid rational y coordinate: {e}"))?;
        Ok(Self::affine(x, y))
    }
}

#[derive(Clone, Debug)]
struct RationalCurve {
    a: BigRational,
    b: BigRational,
}

impl RationalCurve {
    fn new(a: BigRational, b: BigRational) -> Result<Self, String> {
        let discriminant_factor = BigRational::from_integer(BigInt::from(4)) * &a * &a * &a
            + BigRational::from_integer(BigInt::from(27)) * &b * &b;
        if discriminant_factor.is_zero() {
            return Err("singular rational short-Weierstrass curve".into());
        }
        Ok(Self { a, b })
    }

    fn on_curve(&self, point: &RationalPoint) -> bool {
        match point {
            RationalPoint::Infinity => true,
            RationalPoint::Affine(x, y) => y * y == x * x * x + &self.a * x + &self.b,
        }
    }

    fn add(
        &self,
        left: &RationalPoint,
        right: &RationalPoint,
        work: &mut QuadraticChabautyWork,
    ) -> Result<RationalPoint, String> {
        work.global_group_ops += 1;
        match (left, right) {
            (RationalPoint::Infinity, point) | (point, RationalPoint::Infinity) => {
                Ok(point.clone())
            }
            (RationalPoint::Affine(x1, y1), RationalPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 + y2 == BigRational::zero() {
                        return Ok(RationalPoint::Infinity);
                    }
                    if y1 != y2 {
                        return Err("equal-x distinct rational points are not inverses".into());
                    }
                    if y1.is_zero() {
                        return Ok(RationalPoint::Infinity);
                    }
                    let slope = (BigRational::from_integer(BigInt::from(3)) * x1 * x1 + &self.a)
                        / (BigRational::from_integer(BigInt::from(2)) * y1);
                    let x3 = &slope * &slope - BigRational::from_integer(BigInt::from(2)) * x1;
                    let y3 = &slope * (x1 - &x3) - y1;
                    return Ok(RationalPoint::affine(x3, y3));
                }
                let slope = (y2 - y1) / (x2 - x1);
                let x3 = &slope * &slope - x1 - x2;
                let y3 = &slope * (x1 - &x3) - y1;
                Ok(RationalPoint::affine(x3, y3))
            }
        }
    }

    fn scalar_mul(
        &self,
        mut scalar: u64,
        point: &RationalPoint,
        work: &mut QuadraticChabautyWork,
    ) -> Result<RationalPoint, String> {
        let mut out = RationalPoint::Infinity;
        let mut addend = point.clone();
        while scalar != 0 {
            if scalar & 1 == 1 {
                out = self.add(&out, &addend, work)?;
            }
            scalar >>= 1;
            if scalar != 0 {
                addend = self.add(&addend, &addend, work)?;
            }
        }
        Ok(out)
    }
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
enum FpPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
struct FpCurve {
    p: u64,
    a: u64,
    b: u64,
}

impl FpCurve {
    fn on_curve(&self, point: FpPoint) -> bool {
        match point {
            FpPoint::Infinity => true,
            FpPoint::Affine(x, y) => {
                (y as u128 * y as u128 % self.p as u128)
                    == ((x as u128 * x as u128 % self.p as u128 * x as u128
                        + self.a as u128 * x as u128
                        + self.b as u128)
                        % self.p as u128)
            }
        }
    }

    fn add(&self, left: FpPoint, right: FpPoint) -> Result<FpPoint, String> {
        match (left, right) {
            (FpPoint::Infinity, point) | (point, FpPoint::Infinity) => Ok(point),
            (FpPoint::Affine(x1, y1), FpPoint::Affine(x2, y2)) => {
                if x1 == x2 && (y1 + y2) % self.p == 0 {
                    return Ok(FpPoint::Infinity);
                }
                let slope = if x1 == x2 && y1 == y2 {
                    if y1 == 0 {
                        return Ok(FpPoint::Infinity);
                    }
                    let numerator =
                        (3 * (x1 as u128 * x1 as u128) + self.a as u128) % self.p as u128;
                    let denominator = mod_inv_u64(2 * y1 % self.p, self.p)?;
                    (numerator * denominator as u128 % self.p as u128) as u64
                } else {
                    let numerator = (y2 + self.p - y1) % self.p;
                    let denominator = mod_inv_u64((x2 + self.p - x1) % self.p, self.p)?;
                    (numerator as u128 * denominator as u128 % self.p as u128) as u64
                };
                let x3 =
                    ((slope as u128 * slope as u128 + 2 * self.p as u128 - x1 as u128 - x2 as u128)
                        % self.p as u128) as u64;
                let y3 = ((slope as u128 * ((x1 + self.p - x3) % self.p) as u128 + self.p as u128
                    - y1 as u128)
                    % self.p as u128) as u64;
                Ok(FpPoint::Affine(x3, y3))
            }
        }
    }

    fn scalar_mul(&self, mut point: FpPoint, mut scalar: u64) -> Result<FpPoint, String> {
        let mut out = FpPoint::Infinity;
        while scalar != 0 {
            if scalar & 1 == 1 {
                out = self.add(out, point)?;
            }
            scalar >>= 1;
            if scalar != 0 {
                point = self.add(point, point)?;
            }
        }
        Ok(out)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct CoordinateTarget {
    pub x: u64,
    pub y: u64,
}

#[derive(Debug)]
struct ConstructedLift {
    point: RationalPoint,
    coefficient: u64,
    global_relation_certified: bool,
    reduction_certified: bool,
    modular_relation_certified: bool,
}

struct QuadraticChabautyAdmission {
    status: String,
    candidates: Vec<String>,
}

fn mod_pow_u64(mut a: u64, mut exponent: u64, p: u64) -> u64 {
    let mut out = 1u64;
    while exponent != 0 {
        if exponent & 1 == 1 {
            out = (out as u128 * a as u128 % p as u128) as u64;
        }
        a = (a as u128 * a as u128 % p as u128) as u64;
        exponent >>= 1;
    }
    out
}

fn mod_inv_u64(a: u64, p: u64) -> Result<u64, String> {
    if a.is_multiple_of(p) {
        return Err("zero finite-field denominator".into());
    }
    Ok(mod_pow_u64(a, p - 2, p))
}

fn mod_inv_bigint(a: &BigInt, p: &BigInt) -> Result<BigInt, String> {
    let residue = a.mod_floor(p);
    let gcd = residue.extended_gcd(p);
    if !gcd.gcd.is_one() {
        return Err("rational coordinate denominator is not invertible at the source prime".into());
    }
    Ok(gcd.x.mod_floor(p))
}

fn reduce_rational(value: &BigRational, p: &BigInt) -> Result<BigInt, String> {
    let numerator = value.numer().mod_floor(p);
    let denominator = mod_inv_bigint(value.denom(), p)?;
    Ok((numerator * denominator).mod_floor(p))
}

fn reduce_global_point(
    point: &RationalPoint,
    p: &BigInt,
    work: &mut QuadraticChabautyWork,
) -> Result<FpPoint, String> {
    work.coordinate_reductions += 1;
    match point {
        RationalPoint::Infinity => Ok(FpPoint::Infinity),
        RationalPoint::Affine(x, y) => {
            let x = reduce_rational(x, p)?
                .to_u64_digits()
                .1
                .first()
                .copied()
                .unwrap_or(0);
            let y = reduce_rational(y, p)?
                .to_u64_digits()
                .1
                .first()
                .copied()
                .unwrap_or(0);
            Ok(FpPoint::Affine(x, y))
        }
    }
}

fn exact_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut divisor = 3u64;
    while divisor <= n / divisor {
        if n.is_multiple_of(divisor) {
            return false;
        }
        divisor += 2;
    }
    true
}

fn source_point_count(curve: FpCurve, work: &mut QuadraticChabautyWork) -> u64 {
    let mut count = 1u64;
    for x in 0..curve.p {
        for y in 0..curve.p {
            work.source_curve_checks += 1;
            if curve.on_curve(FpPoint::Affine(x, y)) {
                count += 1;
            }
        }
    }
    count
}

fn exact_point_order(
    curve: FpCurve,
    point: FpPoint,
    upper_bound: u64,
    work: &mut QuadraticChabautyWork,
) -> Result<u64, String> {
    let mut current = FpPoint::Infinity;
    for order in 1..=upper_bound {
        current = curve.add(current, point)?;
        work.source_group_ops += 1;
        if current == FpPoint::Infinity {
            return Ok(order);
        }
    }
    Err("finite point order was not found within the source point-count bound".into())
}

fn rational(value: &str) -> Result<BigRational, String> {
    value
        .parse::<BigRational>()
        .map_err(|e| format!("invalid rational input {value:?}: {e}"))
}

fn validate_certificate(
    config: &QuadraticChabautyConfig,
    work: &mut QuadraticChabautyWork,
) -> Result<(RationalCurve, RationalPoint, FpCurve, FpPoint), String> {
    work.setup_checks += 1;
    if config.schema != "quadratic-chabauty-input/v1"
        || config.protocol != "EXP-QC-RANK1-37A-P11-20261223-V1"
        || config.rank_certificate != RANK_CERTIFICATE
        || config.modulus != 11
        || config.source_order != 17
        || config.source_a != 6
        || config.source_b != 5
        || config.source_generator != [0, 4]
        || config.global_multiple_bound != 16
        || config.padic_precision < 2
    {
        return Err("input does not match the frozen certified 37.a1/p11 construction".into());
    }
    let global = RationalCurve::new(rational(&config.global_a)?, rational(&config.global_b)?)?;
    if global.a != rational("-16")? || global.b != rational("16")? {
        return Err("rank certificate does not describe the supplied global model".into());
    }
    let generator = RationalPoint::parse(&config.global_generator)?;
    let expected_generator = RationalPoint::parse(&["0".into(), "4".into()])?;
    if generator != expected_generator {
        return Err("rank certificate does not describe the supplied global generator".into());
    }
    work.global_curve_checks += 1;
    if !global.on_curve(&generator) {
        return Err("global generator is not on the certified curve".into());
    }

    let original_x = match &generator {
        RationalPoint::Affine(x, _) => x / BigRational::from_integer(BigInt::from(4)),
        RationalPoint::Infinity => return Err("global generator is infinity".into()),
    };
    let original_y = match &generator {
        RationalPoint::Affine(_, y) => {
            y / BigRational::from_integer(BigInt::from(8))
                - BigRational::new(BigInt::one(), BigInt::from(2))
        }
        RationalPoint::Infinity => return Err("global generator is infinity".into()),
    };
    work.model_transformation_check();
    if original_y.clone() * &original_y + &original_y
        != original_x.clone() * &original_x * &original_x - &original_x
    {
        return Err("LMFDB minimal-model transformation does not replay".into());
    }

    let p = BigInt::from(config.modulus);
    let discriminant_factor =
        BigInt::from(4) * BigInt::from(-16).pow(3) + BigInt::from(27) * BigInt::from(16).pow(2);
    if discriminant_factor.mod_floor(&p).is_zero() {
        return Err("source prime has bad reduction".into());
    }
    if reduce_rational(&global.a, &p)? != BigInt::from(config.source_a)
        || reduce_rational(&global.b, &p)? != BigInt::from(config.source_b)
    {
        return Err("global curve does not reduce to the declared source curve".into());
    }
    let source = FpCurve {
        p: config.modulus,
        a: config.source_a,
        b: config.source_b,
    };
    let source_generator = FpPoint::Affine(config.source_generator[0], config.source_generator[1]);
    work.source_curve_checks += 1;
    if !source.on_curve(source_generator) {
        return Err("source generator is not on the source curve".into());
    }
    let reduced_generator = reduce_global_point(&generator, &p, work)?;
    if reduced_generator != source_generator {
        return Err("global generator reduction does not have the declared known logarithm".into());
    }
    Ok((global, generator, source, source_generator))
}

impl QuadraticChabautyWork {
    fn model_transformation_check(&mut self) {
        self.setup_checks += 1;
    }
}

fn construct_global_lift(
    global: &RationalCurve,
    generator: &RationalPoint,
    source: FpCurve,
    source_generator: FpPoint,
    target: CoordinateTarget,
    bound: u64,
    work: &mut QuadraticChabautyWork,
) -> Result<ConstructedLift, String> {
    let source_target = FpPoint::Affine(target.x, target.y);
    work.source_curve_checks += 1;
    if !source.on_curve(source_target) {
        return Err("coordinate target is not on the source curve".into());
    }
    let p = BigInt::from(source.p);
    let mut multiple = RationalPoint::Infinity;
    let mut matches = Vec::new();
    for coefficient in 1..=bound {
        multiple = global.add(&multiple, generator, work)?;
        if reduce_global_point(&multiple, &p, work)? == source_target {
            matches.push((coefficient, multiple.clone()));
        }
    }
    if matches.len() != 1 {
        return Err(format!(
            "coordinate target has {} bounded global lifts; exactly one is required",
            matches.len()
        ));
    }
    let (coefficient, point) = matches.remove(0);
    work.global_curve_checks += 2;
    if !global.on_curve(&point) || !global.on_curve(generator) {
        return Err("constructed global lift failed the on-curve certificate".into());
    }
    let relation = global.scalar_mul(coefficient, generator, work)?;
    let global_relation_certified = relation == point;
    let reduction_certified = reduce_global_point(&point, &p, work)? == source_target;
    let modular_relation = source.scalar_mul(source_generator, coefficient)?;
    work.source_group_ops += 1;
    let modular_relation_certified = modular_relation == source_target;
    if !global_relation_certified || !reduction_certified || !modular_relation_certified {
        return Err("constructed global or modular relation certificate failed".into());
    }
    Ok(ConstructedLift {
        point,
        coefficient,
        global_relation_certified,
        reduction_certified,
        modular_relation_certified,
    })
}

fn admit_quadratic_chabauty(
    _global_target: &RationalPoint,
    _global_generator: &RationalPoint,
) -> QuadraticChabautyAdmission {
    QuadraticChabautyAdmission {
        status: "blocked".into(),
        candidates: Vec::new(),
    }
}

pub fn construct_rank_one_panel(
    config: &QuadraticChabautyConfig,
) -> Result<QuadraticChabautyReport, String> {
    let mut work = QuadraticChabautyWork::default();
    let (global, generator, source, source_generator) = validate_certificate(config, &mut work)?;
    let source_point_count = source_point_count(source, &mut work);
    let source_order_prime = exact_prime_u64(config.source_order);
    if source_point_count != config.source_order || !source_order_prime {
        return Err("exact source point count is not the declared prime order".into());
    }
    let generator_order =
        exact_point_order(source, source_generator, config.source_order, &mut work)?;
    if generator_order != config.source_order {
        return Err("known-log generator does not generate the full prime-order source".into());
    }
    let trace = config.modulus as i64 + 1 - source_point_count as i64;
    let good_ordinary_reduction = !trace.unsigned_abs().is_multiple_of(config.modulus);
    if !good_ordinary_reduction {
        return Err("quadratic-Chabauty construction requires good ordinary reduction".into());
    }

    let mut rows = Vec::with_capacity(config.source_order as usize - 1);
    for evaluator_scalar in 1..config.source_order {
        let target = source.scalar_mul(source_generator, evaluator_scalar)?;
        work.source_group_ops += 1;
        let FpPoint::Affine(x, y) = target else {
            return Err("evaluator reached the identity before the exhaustive panel ended".into());
        };
        let constructed = construct_global_lift(
            &global,
            &generator,
            source,
            source_generator,
            CoordinateTarget { x, y },
            config.global_multiple_bound,
            &mut work,
        )?;
        let admission = admit_quadratic_chabauty(&constructed.point, &generator);
        rows.push(GlobalLiftRow {
            target: [x, y],
            lifted_target: constructed.point.serialize()?,
            construction_coefficient: constructed.coefficient.to_string(),
            global_relation_certified: constructed.global_relation_certified,
            reduction_certified: constructed.reduction_certified,
            modular_relation_certified: constructed.modular_relation_certified,
            quadratic_chabauty_status: admission.status,
            quadratic_chabauty_candidates: admission.candidates,
        });
    }
    let certified_global_lifts = rows
        .iter()
        .filter(|row| row.global_relation_certified && row.reduction_certified)
        .count();
    let certified_modular_relations = rows
        .iter()
        .filter(|row| row.modular_relation_certified)
        .count();
    work.finalize();
    Ok(QuadraticChabautyReport {
        schema: "quadratic-chabauty-rank-one-lift/v1".into(),
        protocol: config.protocol.clone(),
        rank_certificate: config.rank_certificate.clone(),
        rank_certificate_url: RANK_CERTIFICATE_URL.into(),
        certified_mordell_weil_rank: 1,
        certified_rational_torsion_order: 1,
        global_a: config.global_a.clone(),
        global_b: config.global_b.clone(),
        global_generator: config.global_generator.clone(),
        modulus: config.modulus,
        source_order: config.source_order,
        source_a: config.source_a,
        source_b: config.source_b,
        source_generator: config.source_generator,
        global_multiple_bound: config.global_multiple_bound,
        padic_precision: config.padic_precision,
        model_transformation_verified: true,
        source_point_count,
        source_order_prime,
        generator_order,
        generator_known_log: 1,
        trace_of_frobenius: trace,
        good_ordinary_reduction,
        coordinate_input_only: true,
        construction_method: "bounded exact global-multiple enumeration from coordinate targets; generic synthetic construction, not quadratic Chabauty".into(),
        targets_evaluated: rows.len(),
        certified_global_lifts,
        certified_modular_relations,
        quadratic_chabauty_status: "blocked".into(),
        quadratic_chabauty_candidates: 0,
        quadratic_chabauty_recoveries: 0,
        quadratic_chabauty_blocker: QC_BLOCKER.into(),
        targets: rows,
        work,
        scope: "certified rank-one bounded global-lift construction with exact global and modular relation certificates; no quadratic-Chabauty recovery, general-target, ECDLP, or performance claim".into(),
    })
}

fn replay_finite_scalar(
    curve: FpCurve,
    generator: FpPoint,
    scalar: u64,
    work: &mut QuadraticChabautyWork,
) -> Result<FpPoint, String> {
    let mut out = FpPoint::Infinity;
    for _ in 0..scalar {
        out = curve.add(out, generator)?;
        work.replay_group_ops += 1;
    }
    Ok(out)
}

pub fn replay_rank_one_panel(
    report: &QuadraticChabautyReport,
) -> Result<QuadraticChabautyReplayReport, String> {
    if report.quadratic_chabauty_recoveries != 0 || report.quadratic_chabauty_candidates != 0 {
        return Err("replay refuses an unimplemented quadratic-Chabauty recovery claim".into());
    }
    let config = QuadraticChabautyConfig {
        schema: "quadratic-chabauty-input/v1".into(),
        protocol: report.protocol.clone(),
        rank_certificate: report.rank_certificate.clone(),
        global_a: report.global_a.clone(),
        global_b: report.global_b.clone(),
        global_generator: report.global_generator.clone(),
        modulus: report.modulus,
        source_order: report.source_order,
        source_a: report.source_a,
        source_b: report.source_b,
        source_generator: report.source_generator,
        global_multiple_bound: report.global_multiple_bound,
        padic_precision: report.padic_precision,
    };
    let mut work = QuadraticChabautyWork::default();
    let (global, generator, source, source_generator) = validate_certificate(&config, &mut work)?;
    if source_point_count(source, &mut work) != report.source_point_count
        || exact_point_order(source, source_generator, report.source_order, &mut work)?
            != report.generator_order
    {
        return Err("replay disagrees with the source order certificate".into());
    }
    let p = BigInt::from(report.modulus);
    let mut seen = HashSet::new();
    let mut global_relations_replayed = 0usize;
    let mut modular_relations_replayed = 0usize;
    for row in &report.targets {
        if !seen.insert(row.target) {
            return Err("duplicate coordinate target in replay report".into());
        }
        let lifted = RationalPoint::parse(&row.lifted_target)?;
        work.global_curve_checks += 1;
        if !global.on_curve(&lifted) {
            return Err("mutated lifted target is not on the global curve".into());
        }
        let coefficient = row.construction_coefficient.parse::<u64>().map_err(|e| {
            format!(
                "invalid construction coefficient {}: {e}",
                row.construction_coefficient
            )
        })?;
        if coefficient == 0 || coefficient > report.global_multiple_bound {
            return Err("construction coefficient is outside the frozen bound".into());
        }
        if global.scalar_mul(coefficient, &generator, &mut work)? != lifted {
            return Err("independent exact global scalar replay failed".into());
        }
        global_relations_replayed += 1;
        let target = FpPoint::Affine(row.target[0], row.target[1]);
        work.source_curve_checks += 1;
        if !source.on_curve(target) || reduce_global_point(&lifted, &p, &mut work)? != target {
            return Err("independent global-to-source reduction replay failed".into());
        }
        if replay_finite_scalar(source, source_generator, coefficient, &mut work)? != target {
            return Err("independent modular scalar replay failed".into());
        }
        modular_relations_replayed += 1;
        if !row.global_relation_certified
            || !row.reduction_certified
            || !row.modular_relation_certified
            || row.quadratic_chabauty_status != "blocked"
            || !row.quadratic_chabauty_candidates.is_empty()
        {
            return Err("row claims a certificate outside the implemented replay scope".into());
        }
    }
    if seen.len() != report.source_order as usize - 1
        || report.targets_evaluated != seen.len()
        || report.certified_global_lifts != global_relations_replayed
        || report.certified_modular_relations != modular_relations_replayed
    {
        return Err("replay panel is incomplete or its aggregate counts disagree".into());
    }
    Ok(QuadraticChabautyReplayReport {
        schema: "quadratic-chabauty-rank-one-replay/v1".into(),
        coordinate_input_only: true,
        targets_replayed: seen.len(),
        global_relations_replayed,
        modular_relations_replayed,
        all_replayed: true,
        quadratic_chabauty_recoveries_accepted: 0,
        scope: "separate double-and-add global and repeated-addition modular replay; no quadratic-Chabauty recovery accepted".into(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn config() -> QuadraticChabautyConfig {
        serde_json::from_str(include_str!(
            "../../tests/fixtures/quadratic_chabauty_p11.json"
        ))
        .unwrap()
    }

    #[test]
    fn rank_one_panel_has_exact_global_and_modular_certificates() {
        let report = construct_rank_one_panel(&config()).unwrap();
        assert_eq!(report.certified_mordell_weil_rank, 1);
        assert_eq!(report.certified_rational_torsion_order, 1);
        assert!(report.model_transformation_verified);
        assert_eq!(report.source_point_count, 17);
        assert_eq!(report.generator_order, 17);
        assert_eq!(report.generator_known_log, 1);
        assert_eq!(report.trace_of_frobenius, -5);
        assert!(report.good_ordinary_reduction);
        assert_eq!(report.targets_evaluated, 16);
        assert_eq!(report.certified_global_lifts, 16);
        assert_eq!(report.certified_modular_relations, 16);
        assert_eq!(report.quadratic_chabauty_status, "blocked");
        assert_eq!(report.quadratic_chabauty_recoveries, 0);
        assert!(report.work.total_charged_ops > 0);
        let replay = replay_rank_one_panel(&report).unwrap();
        assert!(replay.all_replayed);
        assert_eq!(replay.targets_replayed, 16);
        let repeat = construct_rank_one_panel(&config()).unwrap();
        assert_eq!(
            serde_json::to_vec(&report).unwrap(),
            serde_json::to_vec(&repeat).unwrap()
        );
    }

    #[test]
    fn wrong_rank_certificate_and_singular_model_are_rejected() {
        let mut wrong = config();
        wrong.rank_certificate = "LMFDB:389.a1".into();
        assert!(construct_rank_one_panel(&wrong)
            .unwrap_err()
            .contains("frozen certified"));
        let mut singular = config();
        singular.global_a = "0".into();
        singular.global_b = "0".into();
        assert!(construct_rank_one_panel(&singular)
            .unwrap_err()
            .contains("singular"));
    }

    #[test]
    fn mutated_lift_is_rejected_by_independent_replay() {
        let mut report = construct_rank_one_panel(&config()).unwrap();
        report.targets[0].lifted_target[1] = "5".into();
        assert!(replay_rank_one_panel(&report)
            .unwrap_err()
            .contains("mutated lifted target"));
    }

    #[test]
    fn inverse_coordinate_target_selects_order_complement_relation() {
        let cfg = config();
        let report = construct_rank_one_panel(&cfg).unwrap();
        let first = &report.targets[0];
        let inverse = report
            .targets
            .iter()
            .find(|row| row.target == [0, 7])
            .unwrap();
        assert_eq!(first.target, [0, 4]);
        assert_eq!(first.construction_coefficient, "1");
        assert_eq!(inverse.construction_coefficient, "16");
        let first_point = RationalPoint::parse(&first.lifted_target).unwrap();
        let inverse_point = RationalPoint::parse(&inverse.lifted_target).unwrap();
        assert_ne!(first_point, inverse_point);
        assert!(inverse.modular_relation_certified);
    }

    #[test]
    fn coordinate_constructor_rejects_off_curve_and_incomplete_targets() {
        let cfg = config();
        let mut work = QuadraticChabautyWork::default();
        let (global, generator, source, source_generator) =
            validate_certificate(&cfg, &mut work).unwrap();
        let error = construct_global_lift(
            &global,
            &generator,
            source,
            source_generator,
            CoordinateTarget { x: 0, y: 0 },
            16,
            &mut work,
        )
        .unwrap_err();
        assert!(error.contains("not on the source curve"));
        let error = construct_global_lift(
            &global,
            &generator,
            source,
            source_generator,
            CoordinateTarget { x: 0, y: 7 },
            15,
            &mut work,
        )
        .unwrap_err();
        assert!(error.contains("0 bounded global lifts"));
    }

    #[test]
    fn replay_rejects_wrong_coefficient_and_qc_substitution() {
        let mut report = construct_rank_one_panel(&config()).unwrap();
        report.targets[0].construction_coefficient = "2".into();
        assert!(replay_rank_one_panel(&report)
            .unwrap_err()
            .contains("global scalar replay"));
        let mut report = construct_rank_one_panel(&config()).unwrap();
        report.quadratic_chabauty_recoveries = 1;
        assert!(replay_rank_one_panel(&report)
            .unwrap_err()
            .contains("refuses"));
    }
}
