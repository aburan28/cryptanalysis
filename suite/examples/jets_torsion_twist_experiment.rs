//! Deterministic driver for the jets/torsion/shared-x twist protocol.
//!
//! This is an executable implementation of the common input layer, A0, A2/B1,
//! the homogeneous accounting inputs for A3, and C1.  Stages whose required
//! machinery is not implemented emit `BLOCKED`; this program never turns an
//! unimplemented or capped run into a scientific verdict.
//!
//! The recursive Semaev polynomials are evaluated as binary forms of fixed
//! formal degree.  In particular, dropped leading coefficients are retained in
//! the Sylvester matrices and represent roots at infinity.  A raw zero without
//! a semantic group witness is therefore an implementation failure, not an
//! expected "resultant artifact".

use cryptanalysis_suite::cryptanalysis::jets_torsion_twist::{
    AffinePoint, Fp, FpOpCounts, Jet, Point, ShortWeierstrass,
};
use rand_chacha::{
    rand_core::{RngCore, SeedableRng},
    ChaCha20Rng,
};
use serde::Serialize;
use serde_json::{json, Value};
use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};
use std::error::Error;
use std::fmt;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::rc::Rc;

const PROTOCOL_VERSION: &str = "1.1";
const RNG_CONTEXT_PREFIX: &str = "ecdlp-panel-v1.1";
const MASTER_HEX: &str = "7a1d0e4c9b2f6e8853a0c1d2e3f40596b7c8d9eaf0012345678a9bcd0ef1a2b3";
const ALL_STAGES: &[&str] = &[
    "A0", "A1", "A2.0", "A2", "B1", "C0", "C1.0", "C1", "C2", "C3", "C4", "B2", "B3", "B4", "A3",
    "B5",
];
const IMPLEMENTED_STAGES: &[&str] = &["A0", "A2", "B1", "C1.0", "C1", "A3"];

#[derive(Debug)]
enum DriverError {
    Message(String),
    TCheck(String),
}

impl fmt::Display for DriverError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Message(message) | Self::TCheck(message) => f.write_str(message),
        }
    }
}
impl Error for DriverError {}

fn message<T: Into<String>>(text: T) -> Box<dyn Error> {
    Box::new(DriverError::Message(text.into()))
}
fn tcheck<T: Into<String>>(text: T) -> Box<dyn Error> {
    Box::new(DriverError::TCheck(text.into()))
}

#[derive(Clone, Debug)]
struct Config {
    instances: Vec<String>,
    stages: BTreeSet<String>,
    out: PathBuf,
    m: usize,
    target_count_override: Option<usize>,
    cli_targets: Vec<(u64, u64)>,
    cli_targets_only: bool,
    max_tuples: Option<u64>,
    master: [u8; 32],
}

impl Default for Config {
    fn default() -> Self {
        Self {
            instances: vec!["I1s".into(), "I2s".into(), "I1m".into(), "I2m".into()],
            stages: ALL_STAGES
                .iter()
                .map(|stage| (*stage).to_string())
                .collect(),
            out: PathBuf::from("research/jets_torsion_twist_experiments_20261218/out"),
            m: 3,
            target_count_override: None,
            cli_targets: Vec::new(),
            cli_targets_only: false,
            max_tuples: None,
            master: [0; 32],
        }
    }
}

fn usage() {
    println!(
        "jets_torsion_twist_experiment\n\
         --instances I1s,I2s,I1m,I2m   selected instances (default: all)\n\
         --stages A0,A2,B1,C1,A3       selected stages (default: all, BLOCKED where unimplemented)\n\
         --m 2|3|4                     summands; S3/S4/S5 target polynomials (default 3)\n\
         --out PATH                    output directory\n\
         --target-count N              diagnostic target cap; marks run non-protocol\n\
         --target X:Y                  arbitrary on-curve case study; requires one instance\n\
         --cli-targets-only            skip generated planted/random/control/arbitrary-x targets\n\
         --max-tuples N                cap each enumeration; an exceeded cap is BLOCKED\n\
         --master-seed HEX             replay seed (default: frozen SEEDS.json root)"
    );
}

fn parse_hex_seed(text: &str) -> Result<[u8; 32], Box<dyn Error>> {
    if text.len() != 64 {
        return Err(message(
            "master seed must contain exactly 64 hexadecimal digits",
        ));
    }
    let mut result = [0u8; 32];
    for (i, byte) in result.iter_mut().enumerate() {
        *byte = u8::from_str_radix(&text[2 * i..2 * i + 2], 16)
            .map_err(|_| message("master seed is not hexadecimal"))?;
    }
    Ok(result)
}

fn parse_config() -> Result<Option<Config>, Box<dyn Error>> {
    let mut config = Config::default();
    config.master = parse_hex_seed(MASTER_HEX)?;
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        let mut take = |name: &str| -> Result<String, Box<dyn Error>> {
            args.next()
                .ok_or_else(|| message(format!("{name} requires a value")))
        };
        match arg.as_str() {
            "-h" | "--help" => {
                usage();
                return Ok(None);
            }
            "--instances" | "--instance" => {
                config.instances = take(&arg)?
                    .split(',')
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(str::to_string)
                    .collect();
            }
            "--stages" | "--stage" => {
                config.stages = take(&arg)?
                    .split(',')
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(str::to_ascii_uppercase)
                    .collect();
            }
            "--out" => config.out = PathBuf::from(take(&arg)?),
            "--m" => config.m = take(&arg)?.parse()?,
            "--target-count" => config.target_count_override = Some(take(&arg)?.parse()?),
            "--max-tuples" => config.max_tuples = Some(take(&arg)?.parse()?),
            "--master-seed" => config.master = parse_hex_seed(&take(&arg)?)?,
            "--cli-targets-only" => config.cli_targets_only = true,
            "--target" => {
                let value = take(&arg)?;
                let (x, y) = value
                    .split_once(':')
                    .ok_or_else(|| message("--target must have the form X:Y"))?;
                config.cli_targets.push((x.parse()?, y.parse()?));
            }
            _ => return Err(message(format!("unknown argument {arg}"))),
        }
    }
    if config.instances.is_empty()
        || config
            .instances
            .iter()
            .any(|id| !["I1s", "I2s", "I1m", "I2m"].contains(&id.as_str()))
    {
        return Err(message("instances must be drawn from I1s,I2s,I1m,I2m"));
    }
    if !(2..=4).contains(&config.m) {
        return Err(message("--m must be 2, 3, or 4"));
    }
    if !config.cli_targets.is_empty() && config.instances.len() != 1 {
        return Err(message(
            "arbitrary CLI targets require exactly one selected instance",
        ));
    }
    if config
        .stages
        .iter()
        .any(|stage| !ALL_STAGES.contains(&stage.as_str()))
    {
        return Err(message(
            "unknown stage; choose from A0,A1,A2,A3,B1,B2,B3,B4,B5,C0,C1,C2,C3,C4",
        ));
    }
    // Dependencies are real inputs, not optional scientific arms.
    if config.stages.contains("C1") || config.stages.contains("A3") {
        config.stages.insert("A2".into());
    }
    if config.stages.contains("A2") || config.stages.contains("B1") || config.stages.contains("A3")
    {
        config.stages.insert("A0".into());
    }
    Ok(Some(config))
}

#[derive(Clone, Debug, Default, Serialize)]
struct OpCounts {
    additions: u64,
    subtractions: u64,
    multiplications: u64,
    squarings: u64,
    negations: u64,
    inversions: u64,
    combined_m_plus_s_plus_20i: u64,
}

impl From<FpOpCounts> for OpCounts {
    fn from(c: FpOpCounts) -> Self {
        Self {
            additions: c.additions,
            subtractions: c.subtractions,
            multiplications: c.multiplications,
            squarings: c.squarings,
            negations: c.negations,
            inversions: c.inversions,
            combined_m_plus_s_plus_20i: c.multiplications + c.squarings + 20 * c.inversions,
        }
    }
}

#[derive(Clone)]
struct ProtocolRng {
    rng: ChaCha20Rng,
    context: String,
    bytes: u64,
    ledger: Rc<RefCell<BTreeMap<String, u64>>>,
}

impl ProtocolRng {
    fn new(master: &[u8; 32], suffix: String, ledger: Rc<RefCell<BTreeMap<String, u64>>>) -> Self {
        let context = format!("{RNG_CONTEXT_PREFIX}/{suffix}");
        if ledger.borrow().contains_key(&context) {
            panic!("duplicate protocol RNG context {context}");
        }
        ledger.borrow_mut().insert(context.clone(), 0);
        let seed = blake3::derive_key(&context, master);
        Self {
            rng: ChaCha20Rng::from_seed(seed),
            context,
            bytes: 0,
            ledger,
        }
    }

    fn next_u64(&mut self) -> u64 {
        self.bytes += 8;
        *self.ledger.borrow_mut().get_mut(&self.context).unwrap() = self.bytes;
        self.rng.next_u64()
    }

    fn next_u32(&mut self) -> u32 {
        self.bytes += 4;
        *self.ledger.borrow_mut().get_mut(&self.context).unwrap() = self.bytes;
        self.rng.next_u32()
    }

    /// Uniform in `0..upper`, using the exact SEEDS.json rejection rule.
    fn below(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        let threshold = upper.wrapping_neg() % upper;
        loop {
            let value = self.next_u64();
            if value >= threshold {
                return value % upper;
            }
        }
    }

    fn nonzero(&mut self, upper: u64) -> u64 {
        1 + self.below(upper - 1)
    }

    fn bit(&mut self) -> bool {
        self.next_u32() & 1 == 1
    }

    fn field(&mut self, fp: &Fp) -> u64 {
        self.below(fp.modulus())
    }
}

#[derive(Clone, Debug, Serialize)]
struct PointJson {
    x: u64,
    y: u64,
}
impl From<AffinePoint> for PointJson {
    fn from(p: AffinePoint) -> Self {
        Self { x: p.x, y: p.y }
    }
}

#[derive(Clone, Debug, Serialize)]
struct Instance {
    id: String,
    p: u64,
    a: u64,
    b: u64,
    d: i64,
    n: u64,
    twist_n: u64,
    q: Option<u64>,
    twist_q: Option<u64>,
    two_torsion_x: Option<u64>,
    generator: PointJson,
    factor_bound: u64,
    search_prime_count: u64,
    search_draws_at_accepted_prime: u64,
}

impl Instance {
    fn small(&self) -> bool {
        self.id.ends_with('s')
    }
    fn i2(&self) -> bool {
        self.id.starts_with("I2")
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n % 2 == 0 {
        return n == 2;
    }
    let mut d = 3u64;
    while d <= n / d {
        if n % d == 0 {
            return false;
        }
        d += 2;
    }
    true
}

fn find_instance(
    id: &str,
    master: &[u8; 32],
    ledger: Rc<RefCell<BTreeMap<String, u64>>>,
) -> Result<(Instance, ShortWeierstrass), Box<dyn Error>> {
    let (low, high) = if id.ends_with('s') {
        (257, 1021)
    } else {
        (1 << 16, (1 << 17) - 1)
    };
    let mut rng = ProtocolRng::new(master, format!("common/instance-search/{id}"), ledger);
    let mut p = low;
    let mut prime_count = 0u64;
    while p <= high {
        if p % 4 == 3 && is_prime(p) {
            prime_count += 1;
            for draw in 1..=4096u64 {
                let a = rng.nonzero(p);
                let b = rng.nonzero(p);
                let fp = Fp::new(p)?;
                let discriminant =
                    fp.add(fp.mul(4, fp.mul(fp.square(a), a)), fp.mul(27, fp.square(b)));
                if discriminant == 0 {
                    continue;
                }
                let curve = ShortWeierstrass::new(p, a, b)?;
                let n = curve.enumerate_points().len() as u64;
                let twist_n = 2 * p + 2 - n;
                let roots: Vec<u64> = (0..p).filter(|&x| curve.rhs(x) == 0).collect();
                let accepted = if id.starts_with("I1") {
                    is_prime(n) && is_prime(twist_n)
                } else {
                    roots.len() == 1
                        && n % 2 == 0
                        && twist_n % 2 == 0
                        && is_prime(n / 2)
                        && is_prime(twist_n / 2)
                };
                if !accepted {
                    continue;
                }
                let (q, twist_q, two_torsion_x, generator) = if id.starts_with("I1") {
                    let generator = curve
                        .enumerate_points()
                        .into_iter()
                        .find_map(Point::affine)
                        .ok_or_else(|| tcheck("prime-order instance has no affine generator"))?;
                    (None, None, None, generator)
                } else {
                    let q = n / 2;
                    let t = AffinePoint { x: roots[0], y: 0 };
                    let generator = curve
                        .enumerate_points()
                        .into_iter()
                        .filter_map(Point::affine)
                        .map(|p0| curve.double_point(Point::Affine(p0)))
                        .filter_map(|g| g.affine())
                        .find(|&g| {
                            g != t
                                && curve.scalar_mul(u128::from(q), Point::Affine(g))
                                    == Point::Infinity
                        })
                        .ok_or_else(|| {
                            tcheck("I2 search could not construct an order-q generator")
                        })?;
                    (Some(q), Some(twist_n / 2), Some(roots[0]), generator)
                };
                return Ok((
                    Instance {
                        id: id.into(),
                        p,
                        a,
                        b,
                        d: -1,
                        n,
                        twist_n,
                        q,
                        twist_q,
                        two_torsion_x,
                        generator: generator.into(),
                        factor_bound: if id.ends_with('s') { 32 } else { 64 },
                        search_prime_count: prime_count,
                        search_draws_at_accepted_prime: draw,
                    },
                    curve,
                ));
            }
        }
        p += 1;
    }
    Err(message(format!(
        "deterministic instance search exhausted its range for {id}"
    )))
}

#[derive(Clone, Debug, Serialize)]
struct Fiber {
    x: u64,
    rhs: u64,
    chi: i8,
    e_root: Option<u64>,
    twist_root: Option<u64>,
}

fn build_fibers(curve: &ShortWeierstrass) -> Result<Vec<Fiber>, Box<dyn Error>> {
    let fp = curve.field();
    let p = fp.modulus();
    if fp.legendre(p - 1) != -1 {
        return Err(tcheck("d=-1 is not a nonresidue modulo p=3 mod 4"));
    }
    let mut fibers = Vec::with_capacity(p as usize);
    for x in 0..p {
        let rhs = curve.rhs(x);
        let chi = fp.legendre(rhs);
        let e_root = curve.points_with_x(x).first().map(|p| p.y);
        let twist_root = if chi == 0 {
            Some(0)
        } else {
            fp.sqrt(fp.neg(rhs)).map(|y| y.min(fp.neg(y)))
        };
        let e_count = match chi {
            1 => 2,
            0 => 1,
            -1 => 0,
            _ => unreachable!(),
        };
        let twist_count = match chi {
            -1 => 2,
            0 => 1,
            1 => 0,
            _ => unreachable!(),
        };
        if e_count + twist_count != 2
            || e_root.is_some() != (e_count != 0)
            || twist_root.is_some() != (twist_count != 0)
        {
            return Err(tcheck(format!("A0 shared-x fiber law failed at x={x}")));
        }
        fibers.push(Fiber {
            x,
            rhs,
            chi,
            e_root,
            twist_root,
        });
    }
    let n = 1 + fibers
        .iter()
        .map(|f| match f.chi {
            1 => 2usize,
            0 => 1,
            _ => 0,
        })
        .sum::<usize>();
    let twist_n = 1 + fibers
        .iter()
        .map(|f| match f.chi {
            -1 => 2usize,
            0 => 1,
            _ => 0,
        })
        .sum::<usize>();
    if n + twist_n != (2 * p + 2) as usize {
        return Err(tcheck("A0 n+n' != 2p+2"));
    }
    Ok(fibers)
}

#[derive(Clone, Debug, Serialize)]
struct Target {
    id: String,
    class: String,
    point: PointJson,
    coset_t: bool,
    degeneracy_stratum: String,
    ordered_witness: Option<Vec<PointJson>>,
    witness_xs: Option<Vec<u64>>,
}

fn point_is_rational_two_torsion(point: Point, torsion_x: Option<u64>) -> bool {
    matches!(point, Point::Affine(p) if p.y == 0 && Some(p.x) == torsion_x)
}

fn generate_targets(
    config: &Config,
    instance: &Instance,
    curve: &ShortWeierstrass,
    master: &[u8; 32],
    ledger: Rc<RefCell<BTreeMap<String, u64>>>,
) -> Result<Vec<Target>, Box<dyn Error>> {
    let mut targets = Vec::new();
    for (index, &(x, y)) in config.cli_targets.iter().enumerate() {
        let point = curve
            .point(x, y)
            .map_err(|_| message(format!("CLI target {x}:{y} is not on the selected curve")))?;
        let coset_t = instance.q.is_some_and(|q| {
            curve.scalar_mul(u128::from(q), Point::Affine(point)) != Point::Infinity
        });
        targets.push(Target {
            id: format!("cli-{index:04}"),
            class: "arbitrary-cli".into(),
            point: point.into(),
            coset_t,
            degeneracy_stratum: if point.y == 0 {
                "two-torsion"
            } else {
                "ordinary"
            }
            .into(),
            ordered_witness: None,
            witness_xs: None,
        });
    }
    if config.cli_targets_only {
        return Ok(targets);
    }

    let factor_points: Vec<AffinePoint> = (0..instance.factor_bound)
        .filter(|&x| curve.field().legendre(curve.rhs(x)) == 1)
        .flat_map(|x| curve.points_with_x(x))
        .collect();
    if factor_points.is_empty() {
        return Err(tcheck("factor box V_E is empty"));
    }
    let planted_count = config.target_count_override.unwrap_or(64);
    let random_default = if config.m == 4 {
        128
    } else if instance.small() {
        64
    } else {
        1024
    };
    let random_count = config.target_count_override.unwrap_or(random_default);
    let id = &instance.id;

    let mut planted_rng = ProtocolRng::new(
        master,
        format!("common/targets/{id}/planted"),
        ledger.clone(),
    );
    let mut planted = Vec::with_capacity(planted_count);
    while planted.len() < planted_count {
        let mut witness = Vec::with_capacity(config.m);
        let mut sum = Point::Infinity;
        for _ in 0..config.m {
            // F_E already contains both canonical signs.  No extra sign draw
            // belongs to the frozen planted stream.
            let p = factor_points[planted_rng.below(factor_points.len() as u64) as usize];
            sum = curve.add(sum, Point::Affine(p));
            witness.push(p);
        }
        if sum == Point::Infinity || point_is_rational_two_torsion(sum, instance.two_torsion_x) {
            continue;
        }
        let point = sum.affine().unwrap();
        let mut xs: Vec<u64> = witness.iter().map(|p| p.x).collect();
        xs.sort_unstable();
        let index = planted.len();
        let coset_t = instance
            .q
            .is_some_and(|q| curve.scalar_mul(u128::from(q), sum) != Point::Infinity);
        planted.push(Target {
            id: format!("planted-{index:04}"),
            class: "planted".into(),
            point: point.into(),
            coset_t,
            degeneracy_stratum: if point.x < instance.factor_bound {
                "x-in-V".into()
            } else {
                "x-outside-V".into()
            },
            ordered_witness: Some(witness.into_iter().map(PointJson::from).collect()),
            witness_xs: Some(xs),
        });
    }
    targets.extend(planted.iter().cloned());

    let mut control_rng = ProtocolRng::new(master, format!("common/controls/{id}"), ledger.clone());
    for (index, parent) in planted.iter().enumerate() {
        let point = loop {
            let k = control_rng.nonzero(if instance.i2() {
                instance.q.unwrap()
            } else {
                instance.n
            });
            let mut r = curve.scalar_mul(
                u128::from(k),
                Point::Affine(curve.point(instance.generator.x, instance.generator.y)?),
            );
            if parent.coset_t {
                r = curve.add(
                    r,
                    Point::Affine(AffinePoint {
                        x: instance.two_torsion_x.unwrap(),
                        y: 0,
                    }),
                );
            }
            let affine = r.affine().unwrap();
            let stratum = if affine.x < instance.factor_bound {
                "x-in-V"
            } else {
                "x-outside-V"
            };
            if stratum == parent.degeneracy_stratum && affine.y != 0 {
                break affine;
            }
        };
        targets.push(Target {
            id: format!("random-matched-{index:04}"),
            class: "random-matched".into(),
            point: point.into(),
            coset_t: parent.coset_t,
            degeneracy_stratum: parent.degeneracy_stratum.clone(),
            ordered_witness: None,
            witness_xs: None,
        });
    }

    let mut random_rng = ProtocolRng::new(
        master,
        format!("common/targets/{id}/random"),
        ledger.clone(),
    );
    for index in 0..random_count {
        let point = loop {
            let k = random_rng.nonzero(if instance.i2() {
                instance.q.unwrap()
            } else {
                instance.n
            });
            let mut r = curve.scalar_mul(
                u128::from(k),
                Point::Affine(curve.point(instance.generator.x, instance.generator.y)?),
            );
            let coset_t = instance.i2() && random_rng.bit();
            if coset_t {
                r = curve.add(
                    r,
                    Point::Affine(AffinePoint {
                        x: instance.two_torsion_x.unwrap(),
                        y: 0,
                    }),
                );
            }
            if r != Point::Infinity && !point_is_rational_two_torsion(r, instance.two_torsion_x) {
                break r.affine().unwrap();
            }
        };
        let coset_t = instance.q.is_some_and(|q| {
            curve.scalar_mul(u128::from(q), Point::Affine(point)) != Point::Infinity
        });
        targets.push(Target {
            id: format!("random-{index:04}"),
            class: "random".into(),
            point: point.into(),
            coset_t,
            degeneracy_stratum: if point.x < instance.factor_bound {
                "x-in-V".into()
            } else {
                "x-outside-V".into()
            },
            ordered_witness: None,
            witness_xs: None,
        });
    }

    let mut arbitrary_rng =
        ProtocolRng::new(master, format!("common/targets/{id}/arbitrary-x"), ledger);
    for index in 0..random_count {
        let paired_coset = targets
            .iter()
            .find(|target| target.id == format!("random-{index:04}"))
            .map(|target| target.coset_t)
            .unwrap_or(false);
        let (point, coset_t) = loop {
            let x = arbitrary_rng.field(curve.field());
            let sign = arbitrary_rng.bit();
            let points = curve.points_with_x(x);
            if points.is_empty() || (points.len() == 1 && points[0].y == 0 && sign) {
                continue;
            }
            let point = if sign {
                *points.last().unwrap()
            } else {
                points[0]
            };
            if point.y == 0 {
                continue;
            }
            let coset_t = instance.q.is_some_and(|q| {
                curve.scalar_mul(u128::from(q), Point::Affine(point)) != Point::Infinity
            });
            if !instance.i2() || coset_t == paired_coset {
                break (point, coset_t);
            }
        };
        targets.push(Target {
            id: format!("arbitrary-x-{index:04}"),
            class: "arbitrary-x".into(),
            point: point.into(),
            coset_t,
            degeneracy_stratum: if point.x < instance.factor_bound {
                "x-in-V".into()
            } else {
                "x-outside-V".into()
            },
            ordered_witness: None,
            witness_xs: None,
        });
    }
    Ok(targets)
}

/// The common operations needed for fixed-form resultants over Fp and Fp[epsilon].
trait Ring: Copy {
    fn zero(fp: &Fp) -> Self;
    fn constant(fp: &Fp, value: u64) -> Self;
    fn is_zero(self) -> bool;
    fn add(self, fp: &Fp, rhs: Self) -> Self;
    fn sub(self, fp: &Fp, rhs: Self) -> Self;
    fn mul(self, fp: &Fp, rhs: Self) -> Self;
    fn square(self, fp: &Fp) -> Self {
        self.mul(fp, self)
    }
}

impl Ring for u64 {
    fn zero(_: &Fp) -> Self {
        0
    }
    fn constant(fp: &Fp, value: u64) -> Self {
        fp.element(value)
    }
    fn is_zero(self) -> bool {
        self == 0
    }
    fn add(self, fp: &Fp, rhs: Self) -> Self {
        fp.add(self, rhs)
    }
    fn sub(self, fp: &Fp, rhs: Self) -> Self {
        fp.sub(self, rhs)
    }
    fn mul(self, fp: &Fp, rhs: Self) -> Self {
        fp.mul(self, rhs)
    }
    fn square(self, fp: &Fp) -> Self {
        fp.square(self)
    }
}

impl Ring for Jet {
    fn zero(_: &Fp) -> Self {
        Jet::constant(0)
    }
    fn constant(_: &Fp, value: u64) -> Self {
        Jet::constant(value)
    }
    fn is_zero(self) -> bool {
        self.value == 0 && self.derivative == 0
    }
    fn add(self, fp: &Fp, rhs: Self) -> Self {
        Jet::add(self, fp, rhs)
    }
    fn sub(self, fp: &Fp, rhs: Self) -> Self {
        Jet::sub(self, fp, rhs)
    }
    fn mul(self, fp: &Fp, rhs: Self) -> Self {
        Jet::mul(self, fp, rhs)
    }
    fn square(self, fp: &Fp) -> Self {
        Jet::square(self, fp)
    }
}

/// Descending coefficients `[A,-2B,C]` of the formal quadratic S3(X:Z).
fn s3_form<E: Ring>(fp: &Fp, x1: E, x2: E, a: E, b: E) -> [E; 3] {
    let sum = x1.add(fp, x2);
    let product = x1.mul(fp, x2);
    let aa = sum.square(fp).sub(fp, E::constant(fp, 4).mul(fp, product));
    let bb = sum
        .mul(fp, product.add(fp, a))
        .add(fp, E::constant(fp, 2).mul(fp, b));
    let cc = product
        .sub(fp, a)
        .square(fp)
        .sub(fp, E::constant(fp, 4).mul(fp, b).mul(fp, sum));
    [aa, E::zero(fp).sub(fp, E::constant(fp, 2).mul(fp, bb)), cc]
}

/// Formal `(2,2)` resultant. No leading-coefficient normalization is done.
fn resultant_2_2<E: Ring>(fp: &Fp, f: [E; 3], g: [E; 3]) -> E {
    let ac = f[0].mul(fp, g[2]).sub(fp, g[0].mul(fp, f[2]));
    let ab = f[0].mul(fp, g[1]).sub(fp, g[0].mul(fp, f[1]));
    let bc = f[1].mul(fp, g[2]).sub(fp, g[1].mul(fp, f[2]));
    ac.square(fp).sub(fp, ab.mul(fp, bc))
}

fn s4_value<E: Ring>(fp: &Fp, xs: &[E], a: E, b: E) -> E {
    debug_assert_eq!(xs.len(), 4);
    resultant_2_2(
        fp,
        s3_form(fp, xs[0], xs[1], a, b),
        s3_form(fp, xs[2], xs[3], a, b),
    )
}

/// Lagrange coefficients for the five fixed nodes 0,1,2,3,4.  The output is
/// indexed `[input-node][output-coefficient]`, with coefficients ascending.
fn lagrange_five(fp: &Fp) -> [[u64; 5]; 5] {
    let mut output = [[0u64; 5]; 5];
    for j in 0..5u64 {
        let mut numerator = vec![1u64];
        let mut denominator = 1u64;
        for i in 0..5u64 {
            if i == j {
                continue;
            }
            let mut next = vec![0u64; numerator.len() + 1];
            for (degree, &coefficient) in numerator.iter().enumerate() {
                next[degree] = fp.add(next[degree], fp.mul(coefficient, fp.neg(i)));
                next[degree + 1] = fp.add(next[degree + 1], coefficient);
            }
            numerator = next;
            denominator = fp.mul(denominator, fp.sub(j, i));
        }
        let inverse = fp.inverse(denominator).unwrap();
        for degree in 0..5 {
            output[j as usize][degree] = fp.mul(numerator[degree], inverse);
        }
    }
    output
}

fn determinant<E: Ring>(fp: &Fp, matrix: &[Vec<E>]) -> E {
    let n = matrix.len();
    debug_assert!(matrix.iter().all(|row| row.len() == n));
    fn recurse<E: Ring>(
        fp: &Fp,
        matrix: &[Vec<E>],
        columns: &mut [usize],
        used: &mut [bool],
        depth: usize,
        terms: &mut Vec<(E, bool)>,
    ) {
        let n = matrix.len();
        if depth == n {
            let mut inversions = 0usize;
            for i in 0..n {
                for j in i + 1..n {
                    inversions += usize::from(columns[i] > columns[j]);
                }
            }
            let mut product = E::constant(fp, 1);
            for row in 0..n {
                product = product.mul(fp, matrix[row][columns[row]]);
            }
            terms.push((product, inversions % 2 == 1));
            return;
        }
        for column in 0..n {
            if !used[column] {
                used[column] = true;
                columns[depth] = column;
                recurse(fp, matrix, columns, used, depth + 1, terms);
                used[column] = false;
            }
        }
    }
    let mut terms = Vec::new();
    recurse(
        fp,
        matrix,
        &mut vec![0; n],
        &mut vec![false; n],
        0,
        &mut terms,
    );
    terms
        .into_iter()
        .fold(E::zero(fp), |sum, (term, negative)| {
            if negative {
                sum.sub(fp, term)
            } else {
                sum.add(fp, term)
            }
        })
}

/// Formal `(2,4)` Sylvester resultant. The matrix stays 6x6 even when leading
/// coefficients vanish; this is the projective degeneracy rule.
fn resultant_2_4<E: Ring>(fp: &Fp, f: [E; 3], g: [E; 5]) -> E {
    let mut matrix = vec![vec![E::zero(fp); 6]; 6];
    for shift in 0..4 {
        for degree in 0..3 {
            matrix[shift][shift + degree] = f[degree];
        }
    }
    for shift in 0..2 {
        for degree in 0..5 {
            matrix[4 + shift][shift + degree] = g[degree];
        }
    }
    determinant(fp, &matrix)
}

fn s5_value<E: Ring>(fp: &Fp, xs: &[E], a: E, b: E) -> E {
    debug_assert_eq!(xs.len(), 5);
    let interpolation = lagrange_five(fp);
    let mut values = [E::zero(fp); 5];
    for node in 0..5 {
        values[node] = s4_value(
            fp,
            &[xs[2], xs[3], xs[4], E::constant(fp, node as u64)],
            a,
            b,
        );
    }
    let mut quartic = [E::zero(fp); 5];
    for degree in 0..5 {
        for node in 0..5 {
            quartic[degree] = quartic[degree].add(
                fp,
                values[node].mul(fp, E::constant(fp, interpolation[node][degree])),
            );
        }
    }
    // Convert the ascending interpolation coefficients to descending form.
    quartic.reverse();
    resultant_2_4(fp, s3_form(fp, xs[0], xs[1], a, b), quartic)
}

fn semaev_value<E: Ring>(fp: &Fp, xs: &[E], a: E, b: E) -> Result<E, Box<dyn Error>> {
    match xs.len() {
        2 => Ok(xs[0].sub(fp, xs[1])),
        3 => {
            let form = s3_form(fp, xs[0], xs[1], a, b);
            Ok(form[0]
                .mul(fp, xs[2])
                .add(fp, form[1])
                .mul(fp, xs[2])
                .add(fp, form[2]))
        }
        4 => Ok(s4_value(fp, xs, a, b)),
        5 => Ok(s5_value(fp, xs, a, b)),
        _ => Err(message("only S2/S3/S4/S5 are implemented")),
    }
}

fn independent_interpolated_derivative(
    curve: &ShortWeierstrass,
    xs: &[u64],
    coordinate: usize,
) -> Result<u64, Box<dyn Error>> {
    let fp = curve.field();
    let degree = 1usize << (xs.len() - 2);
    if fp.modulus() <= degree as u64 {
        return Err(message(
            "field is too small for exact coordinate-line interpolation",
        ));
    }
    let nodes: Vec<u64> = (0..=degree as u64).collect();
    let values: Vec<u64> = nodes
        .iter()
        .map(|&node| {
            let mut point = xs.to_vec();
            point[coordinate] = node;
            semaev_value(fp, &point, curve.a(), curve.b())
        })
        .collect::<Result<_, _>>()?;
    let mut coefficients = vec![0u64; degree + 1];
    for j in 0..=degree {
        let mut numerator = vec![1u64];
        let mut denominator = 1u64;
        for i in 0..=degree {
            if i == j {
                continue;
            }
            let mut next = vec![0u64; numerator.len() + 1];
            for (power, &coefficient) in numerator.iter().enumerate() {
                next[power] = fp.add(next[power], fp.mul(coefficient, fp.neg(nodes[i])));
                next[power + 1] = fp.add(next[power + 1], coefficient);
            }
            numerator = next;
            denominator = fp.mul(denominator, fp.sub(nodes[j], nodes[i]));
        }
        let scale = fp.mul(values[j], fp.inverse(denominator).unwrap());
        for power in 0..=degree {
            coefficients[power] = fp.add(coefficients[power], fp.mul(scale, numerator[power]));
        }
    }
    let mut derivative = 0u64;
    for power in 1..=degree {
        derivative = fp.add(
            derivative,
            fp.mul(
                fp.mul(fp.element(power as u64), coefficients[power]),
                fp.pow(xs[coordinate], (power - 1) as u64),
            ),
        );
    }
    Ok(derivative)
}

fn semaev_gradient(curve: &ShortWeierstrass, xs: &[u64]) -> Result<Vec<u64>, Box<dyn Error>> {
    let fp = curve.field();
    (0..xs.len())
        .map(|coordinate| {
            let jets: Vec<Jet> = xs
                .iter()
                .enumerate()
                .map(|(i, &x)| Jet::variable(x, u64::from(i == coordinate)))
                .collect();
            Ok(semaev_value(
                fp,
                &jets,
                Jet::constant(curve.a()),
                Jet::constant(curve.b()),
            )?
            .derivative)
        })
        .collect()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Fp2 {
    re: u64,
    im: u64,
}

impl Fp2 {
    fn zero() -> Self {
        Self { re: 0, im: 0 }
    }
    fn real(x: u64) -> Self {
        Self { re: x, im: 0 }
    }
    fn add(self, fp: &Fp, rhs: Self) -> Self {
        Self {
            re: fp.add(self.re, rhs.re),
            im: fp.add(self.im, rhs.im),
        }
    }
    fn sub(self, fp: &Fp, rhs: Self) -> Self {
        Self {
            re: fp.sub(self.re, rhs.re),
            im: fp.sub(self.im, rhs.im),
        }
    }
    fn neg(self, fp: &Fp) -> Self {
        Self {
            re: fp.neg(self.re),
            im: fp.neg(self.im),
        }
    }
    fn mul(self, fp: &Fp, rhs: Self) -> Self {
        Self {
            re: fp.sub(fp.mul(self.re, rhs.re), fp.mul(self.im, rhs.im)),
            im: fp.add(fp.mul(self.re, rhs.im), fp.mul(self.im, rhs.re)),
        }
    }
    fn square(self, fp: &Fp) -> Self {
        self.mul(fp, self)
    }
    fn inverse(self, fp: &Fp) -> Option<Self> {
        let norm = fp.add(fp.square(self.re), fp.square(self.im));
        let inverse = fp.inverse(norm)?;
        Some(Self {
            re: fp.mul(self.re, inverse),
            im: fp.neg(fp.mul(self.im, inverse)),
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Fp2Point {
    Infinity,
    Affine { x: Fp2, y: Fp2 },
}

impl Fp2Point {
    fn real(point: Point) -> Self {
        match point {
            Point::Infinity => Self::Infinity,
            Point::Affine(p) => Self::Affine {
                x: Fp2::real(p.x),
                y: Fp2::real(p.y),
            },
        }
    }
}

fn fp2_neg(fp: &Fp, point: Fp2Point) -> Fp2Point {
    match point {
        Fp2Point::Infinity => Fp2Point::Infinity,
        Fp2Point::Affine { x, y } => Fp2Point::Affine { x, y: y.neg(fp) },
    }
}

fn fp2_frobenius(fp: &Fp, point: Fp2Point) -> Fp2Point {
    match point {
        Fp2Point::Infinity => Fp2Point::Infinity,
        Fp2Point::Affine { x, y } => Fp2Point::Affine {
            x: Fp2 {
                re: x.re,
                im: fp.neg(x.im),
            },
            y: Fp2 {
                re: y.re,
                im: fp.neg(y.im),
            },
        },
    }
}

fn fp2_add(fp: &Fp, a: u64, lhs: Fp2Point, rhs: Fp2Point) -> Result<Fp2Point, Box<dyn Error>> {
    let (px, py, qx, qy) = match (lhs, rhs) {
        (Fp2Point::Infinity, other) | (other, Fp2Point::Infinity) => return Ok(other),
        (Fp2Point::Affine { x: px, y: py }, Fp2Point::Affine { x: qx, y: qy }) => (px, py, qx, qy),
    };
    if px == qx && py.add(fp, qy) == Fp2::zero() {
        return Ok(Fp2Point::Infinity);
    }
    let slope = if px == qx {
        if py == Fp2::zero() {
            return Ok(Fp2Point::Infinity);
        }
        Fp2::real(3)
            .mul(fp, px.square(fp))
            .add(fp, Fp2::real(a))
            .mul(
                fp,
                Fp2::real(2)
                    .mul(fp, py)
                    .inverse(fp)
                    .ok_or_else(|| tcheck("Fp2 doubling denominator vanished"))?,
            )
    } else {
        qy.sub(fp, py).mul(
            fp,
            qx.sub(fp, px)
                .inverse(fp)
                .ok_or_else(|| tcheck("Fp2 chord denominator vanished"))?,
        )
    };
    let x = slope.square(fp).sub(fp, px).sub(fp, qx);
    let y = slope.mul(fp, px.sub(fp, x)).sub(fp, py);
    Ok(Fp2Point::Affine { x, y })
}

fn lift_fiber(fiber: &Fiber) -> Fp2Point {
    match fiber.chi {
        1 => Fp2Point::Affine {
            x: Fp2::real(fiber.x),
            y: Fp2::real(fiber.e_root.unwrap()),
        },
        -1 => Fp2Point::Affine {
            x: Fp2::real(fiber.x),
            y: Fp2 {
                re: 0,
                im: fiber.twist_root.unwrap(),
            },
        },
        0 => Fp2Point::Affine {
            x: Fp2::real(fiber.x),
            y: Fp2::zero(),
        },
        _ => unreachable!(),
    }
}

#[derive(Clone, Debug)]
struct SignWitness {
    /// Factor signs followed by the target sign when present.
    signs: Vec<i8>,
    points: Vec<Fp2Point>,
    rational_sum: Fp2Point,
    twist_sum: Fp2Point,
}

fn semantic_oracle(
    curve: &ShortWeierstrass,
    fibers: &[Fiber],
    xs: &[u64],
    target: Option<AffinePoint>,
) -> Result<Vec<SignWitness>, Box<dyn Error>> {
    let fp = curve.field();
    let base: Vec<Fp2Point> = xs
        .iter()
        .map(|&x| lift_fiber(&fibers[x as usize]))
        .collect();
    for point in &base {
        let frobenius = fp2_frobenius(fp, *point);
        if frobenius != *point && frobenius != fp2_neg(fp, *point) {
            return Err(tcheck(
                "lifted fiber point is neither Frobenius-fixed nor anti-fixed",
            ));
        }
    }
    // The first factor sign is fixed to quotient global negation. A target
    // needs its own sign: Semaev zeros include both +R and -R decompositions.
    let sign_count = 1usize << (xs.len() + usize::from(target.is_some())).saturating_sub(1);
    let target_sign_bit = 1usize << xs.len().saturating_sub(1);
    let mut witnesses = Vec::new();
    for mask in 0..sign_count {
        let mut signs = vec![1i8; xs.len()];
        for (i, sign) in signs.iter_mut().enumerate().skip(1) {
            if mask & (1 << (i - 1)) != 0 {
                *sign = -1;
            }
        }
        let target_sign = if target.is_some() && mask & target_sign_bit != 0 { 1 } else { -1 };
        let mut points = Vec::with_capacity(xs.len() + usize::from(target.is_some()));
        let mut rational_sum = target
            .map(|target| {
                let point = Fp2Point::real(Point::Affine(target));
                if target_sign == 1 { point } else { fp2_neg(fp, point) }
            })
            .unwrap_or(Fp2Point::Infinity);
        let mut total = rational_sum;
        let mut twist_sum = Fp2Point::Infinity;
        if let Some(target) = target {
            let point = Fp2Point::real(Point::Affine(target));
            points.push(if target_sign == 1 { point } else { fp2_neg(fp, point) });
        }
        for (&point, &sign) in base.iter().zip(&signs) {
            let point = if sign == 1 { point } else { fp2_neg(fp, point) };
            total = fp2_add(fp, curve.a(), total, point)?;
            if matches!(point, Fp2Point::Affine { y, .. } if y.im == 0) {
                rational_sum = fp2_add(fp, curve.a(), rational_sum, point)?;
            } else {
                twist_sum = fp2_add(fp, curve.a(), twist_sum, point)?;
            }
            points.push(point);
        }
        if total == Fp2Point::Infinity {
            if target.is_some() {
                signs.push(target_sign);
            }
            // Different sign masks can be the same K-point when they differ
            // only on 2-torsion coordinates.  C-2' counts geometric points,
            // not masks, so remove those duplicates before computing r.
            let global_negative: Vec<Fp2Point> =
                points.iter().map(|&point| fp2_neg(fp, point)).collect();
            if !witnesses.iter().any(|witness: &SignWitness| {
                witness.points == points || witness.points == global_negative
            }) {
                witnesses.push(SignWitness {
                    signs,
                    points,
                    rational_sum,
                    twist_sum,
                });
            }
        }
    }
    Ok(witnesses)
}

#[derive(Clone, Copy, Debug)]
enum BoxFilter {
    All,
    RationalSquares,
    TwistNonresidues,
}

impl BoxFilter {
    fn name(self) -> &'static str {
        match self {
            Self::All => "shared-V",
            Self::RationalSquares => "V_E",
            Self::TwistNonresidues => "V_twist",
        }
    }
    fn accepts(self, fiber: &Fiber) -> bool {
        match self {
            Self::All => true,
            Self::RationalSquares => fiber.chi == 1,
            Self::TwistNonresidues => fiber.chi == -1,
        }
    }
}

#[derive(Clone, Debug, Serialize)]
struct RelationRow {
    target_id: Option<String>,
    target_class: Option<String>,
    xs: Vec<u64>,
    raw_resultant_zero: bool,
    semantic_relation_zero: bool,
    degenerate: bool,
    class: String,
    qr: usize,
    nr: usize,
    torsion: usize,
    mixed_kind: Option<String>,
    signs_mod_global_negation: Vec<Vec<i8>>,
}

#[derive(Clone, Debug, Serialize)]
struct RelationTable {
    scope: String,
    target_id: Option<String>,
    homogeneous: bool,
    m: usize,
    tuples: u64,
    completed: bool,
    raw_zeros: u64,
    non_degenerate_zeros: u64,
    degenerate_zeros: u64,
    pure_e_non_degenerate: u64,
    pure_twist_non_degenerate: u64,
    mixed_non_degenerate: u64,
    op_counts: OpCounts,
    #[serde(skip)]
    rows: Vec<RelationRow>,
}

impl RelationTable {
    fn summary(&self) -> Value {
        serde_json::to_value(self).unwrap()
    }
}

fn mixed_kind(
    curve: &ShortWeierstrass,
    instance: &Instance,
    witness: &SignWitness,
    class: &str,
) -> Result<Option<String>, Box<dyn Error>> {
    if class != "mixed" {
        return Ok(None);
    }
    let fp = curve.field();
    for sum in [witness.rational_sum, witness.twist_sum] {
        if fp2_frobenius(fp, sum) != sum {
            return Err(tcheck("mixed rational partial sum is not Frobenius-fixed"));
        }
        if fp2_add(fp, curve.a(), sum, sum)? != Fp2Point::Infinity {
            return Err(tcheck("mixed partial sums are not 2-torsion"));
        }
    }
    if fp2_frobenius(fp, witness.twist_sum) != fp2_neg(fp, witness.twist_sum) {
        return Err(tcheck(
            "mixed twist partial sum is not Frobenius-anti-fixed",
        ));
    }
    if fp2_add(fp, curve.a(), witness.rational_sum, witness.twist_sum)? != Fp2Point::Infinity {
        return Err(tcheck("mixed partial sums do not sum to infinity"));
    }
    match (witness.rational_sum, witness.twist_sum) {
        (Fp2Point::Infinity, Fp2Point::Infinity) => Ok(Some("mixed-decomposable".into())),
        (Fp2Point::Affine { x: rx, y: ry }, Fp2Point::Affine { x: tx, y: ty }) => {
            if rx == tx && ry == ty && instance.two_torsion_x == Some(rx.re) {
                Ok(Some("mixed-T".into()))
            } else {
                Err(tcheck(
                    "nonzero mixed partial sums are not the shared rational T",
                ))
            }
        }
        _ => Err(tcheck("mixed partial sums violate rational=negative twist")),
    }
}

fn enumerate_table(
    config: &Config,
    instance: &Instance,
    curve: &ShortWeierstrass,
    fibers: &[Fiber],
    target: Option<&Target>,
    filter: BoxFilter,
) -> Result<RelationTable, Box<dyn Error>> {
    curve.field().reset_counts();
    let values: Vec<u64> = (0..instance.factor_bound)
        .filter(|&x| filter.accepts(&fibers[x as usize]))
        .collect();
    let mut indices = vec![0usize; config.m];
    let mut tuples = 0u64;
    let mut rows = Vec::new();
    let mut completed = true;
    let homogeneous = target.is_none();
    let polynomial_weight = config.m + usize::from(!homogeneous);
    'outer: loop {
        if config.max_tuples.is_some_and(|cap| tuples >= cap) {
            completed = false;
            break;
        }
        let xs: Vec<u64> = indices.iter().map(|&i| values[i]).collect();
        let mut polynomial_xs = xs.clone();
        if let Some(target) = target {
            polynomial_xs.push(target.point.x);
        }
        let raw_zero = semaev_value(curve.field(), &polynomial_xs, curve.a(), curve.b())?.is_zero();
        tuples += 1;
        if raw_zero {
            let witnesses = semantic_oracle(
                curve,
                fibers,
                &xs,
                target.map(|t| AffinePoint {
                    x: t.point.x,
                    y: t.point.y,
                }),
            )?;
            if witnesses.is_empty() {
                return Err(tcheck(format!(
                    "projective S{polynomial_weight} raw zero has no semantic witness at {polynomial_xs:?}"
                )));
            }
            let qr = xs.iter().filter(|&&x| fibers[x as usize].chi == 1).count();
            let nr = xs.iter().filter(|&&x| fibers[x as usize].chi == -1).count();
            let torsion = xs.iter().filter(|&&x| fibers[x as usize].chi == 0).count();
            let class = if nr == 0 {
                "pure-E"
            } else if qr == 0 && torsion == 0 {
                "pure-twist"
            } else {
                "mixed"
            };
            let mixed_kind = mixed_kind(curve, instance, &witnesses[0], class)?;
            let mut sorted = polynomial_xs.clone();
            sorted.sort_unstable();
            sorted.dedup();
            let degenerate = sorted.len() != polynomial_xs.len()
                || polynomial_xs.iter().any(|&x| fibers[x as usize].chi == 0);
            rows.push(RelationRow {
                target_id: target.map(|t| t.id.clone()),
                target_class: target.map(|t| t.class.clone()),
                xs,
                raw_resultant_zero: true,
                semantic_relation_zero: true,
                degenerate,
                class: class.into(),
                qr,
                nr,
                torsion,
                mixed_kind,
                signs_mod_global_negation: witnesses.into_iter().map(|w| w.signs).collect(),
            });
        }
        if values.is_empty() {
            break;
        }
        for position in (0..config.m).rev() {
            if indices[position] + 1 < values.len() {
                indices[position] += 1;
                for later in position + 1..config.m {
                    indices[later] = indices[position];
                }
                continue 'outer;
            }
        }
        break;
    }
    let non_degenerate_zeros = rows.iter().filter(|row| !row.degenerate).count() as u64;
    let pure_e_non_degenerate = rows
        .iter()
        .filter(|row| !row.degenerate && row.class == "pure-E")
        .count() as u64;
    let pure_twist_non_degenerate = rows
        .iter()
        .filter(|row| !row.degenerate && row.class == "pure-twist")
        .count() as u64;
    let mixed_non_degenerate = rows
        .iter()
        .filter(|row| !row.degenerate && row.class == "mixed")
        .count() as u64;
    Ok(RelationTable {
        scope: filter.name().into(),
        target_id: target.map(|t| t.id.clone()),
        homogeneous,
        m: config.m,
        tuples,
        completed,
        raw_zeros: rows.len() as u64,
        non_degenerate_zeros,
        degenerate_zeros: rows.len() as u64 - non_degenerate_zeros,
        pure_e_non_degenerate,
        pure_twist_non_degenerate,
        mixed_non_degenerate,
        op_counts: curve.field().counts().into(),
        rows,
    })
}

#[derive(Clone, Debug, Default)]
struct TableSet {
    targets: Vec<RelationTable>,
    homogeneous: Option<RelationTable>,
}

impl TableSet {
    fn complete(&self) -> bool {
        self.targets.iter().all(|table| table.completed)
            && self
                .homogeneous
                .as_ref()
                .is_some_and(|table| table.completed)
    }
    fn summaries(&self) -> Value {
        json!({
            "targets": self.targets.iter().map(RelationTable::summary).collect::<Vec<_>>(),
            "homogeneous": self.homogeneous.as_ref().map(RelationTable::summary),
        })
    }
}

fn enumerate_table_set(
    config: &Config,
    instance: &Instance,
    curve: &ShortWeierstrass,
    fibers: &[Fiber],
    targets: &[Target],
    filter: BoxFilter,
) -> Result<TableSet, Box<dyn Error>> {
    let mut tables = Vec::new();
    for target in targets {
        tables.push(enumerate_table(
            config,
            instance,
            curve,
            fibers,
            Some(target),
            filter,
        )?);
    }
    let homogeneous = enumerate_table(config, instance, curve, fibers, None, filter)?;
    Ok(TableSet {
        targets: tables,
        homogeneous: Some(homogeneous),
    })
}

fn write_relation_files(
    directory: &Path,
    prefix: &str,
    tables: &TableSet,
) -> Result<Value, Box<dyn Error>> {
    fs::create_dir_all(directory)?;
    let raw_path = directory.join(format!("{prefix}_raw.jsonl"));
    let nd_path = directory.join(format!("{prefix}_non_degenerate.jsonl"));
    let mut raw = String::new();
    let mut nondegenerate = String::new();
    for table in tables.targets.iter().chain(tables.homogeneous.iter()) {
        for row in &table.rows {
            let line = serde_json::to_string(row)? + "\n";
            raw.push_str(&line);
            if !row.degenerate {
                nondegenerate.push_str(&line);
            }
        }
    }
    fs::write(&raw_path, raw)?;
    fs::write(&nd_path, nondegenerate)?;
    Ok(json!({
        "raw": raw_path,
        "raw_blake3": blake3::hash(&fs::read(&raw_path)?).to_hex().to_string(),
        "non_degenerate": nd_path,
        "non_degenerate_blake3": blake3::hash(&fs::read(&nd_path)?).to_hex().to_string(),
    }))
}

#[derive(Clone, Debug, Serialize)]
struct StageRecord {
    stage: String,
    instance: String,
    status: String,
    reason: Option<String>,
    data: Value,
}

#[derive(Default)]
struct Output {
    events: Vec<String>,
}

impl Output {
    fn event(&mut self, value: Value) -> Result<(), Box<dyn Error>> {
        let line = serde_json::to_string(&value)?;
        println!("{line}");
        self.events.push(line);
        Ok(())
    }

    fn stage(
        &mut self,
        out: &Path,
        instance: &str,
        stage: &str,
        status: &str,
        reason: Option<String>,
        data: Value,
    ) -> Result<StageRecord, Box<dyn Error>> {
        let record = StageRecord {
            stage: stage.into(),
            instance: instance.into(),
            status: status.into(),
            reason: reason.clone(),
            data,
        };
        let directory = out.join(instance).join(stage);
        fs::create_dir_all(&directory)?;
        let bytes = serde_json::to_vec_pretty(&record)?;
        fs::write(directory.join("stage.json"), &bytes)?;
        self.event(json!({
            "event":"stage", "instance":instance, "stage":stage,
            "status":status, "reason":reason,
            "outputs_hash":blake3::hash(&bytes).to_hex().to_string(),
        }))?;
        Ok(record)
    }

    fn blocked(
        &mut self,
        out: &Path,
        instance: &str,
        stage: &str,
        reason: &str,
    ) -> Result<StageRecord, Box<dyn Error>> {
        self.stage(
            out,
            instance,
            stage,
            "BLOCKED",
            Some(reason.into()),
            json!({"implemented":false}),
        )
    }
}

fn relation_set(tables: &[RelationTable], class: &str) -> BTreeSet<Vec<u64>> {
    tables
        .iter()
        .flat_map(|table| &table.rows)
        .filter(|row| !row.degenerate && row.class == class)
        .map(|row| row.xs.clone())
        .collect()
}

fn run_c10() -> Result<Value, Box<dyn Error>> {
    let curve = ShortWeierstrass::new(7, 6, 0)?;
    let fibers = build_fibers(&curve)?;
    let mut singular_s3 = BTreeSet::new();
    let mut s3_zeros = 0u64;
    let mut s4_zeros = 0u64;
    for x1 in 0..7 {
        for x2 in 0..7 {
            for x3 in 0..7 {
                let xs = [x1, x2, x3];
                if semaev_value(curve.field(), &xs, 6, 0)? != 0 {
                    continue;
                }
                s3_zeros += 1;
                let witnesses = semantic_oracle(&curve, &fibers, &xs, None)?;
                let torsion = witnesses[0]
                    .points
                    .iter()
                    .filter(
                        |point| matches!(point, Fp2Point::Affine { y, .. } if *y == Fp2::zero()),
                    )
                    .count();
                let expected = witnesses.len() >= 2 || torsion >= 2;
                let actual = semaev_gradient(&curve, &xs)?
                    .iter()
                    .all(|&derivative| derivative == 0);
                if actual != expected {
                    return Err(tcheck(format!("C1.0 S3 classifier disagreement at {xs:?}")));
                }
                if actual {
                    singular_s3.insert(xs);
                    let mut sorted = xs;
                    sorted.sort_unstable();
                    if sorted != [0, 1, 6] {
                        return Err(tcheck("C1.0 found a non-all-2-torsion singular S3 zero"));
                    }
                }
            }
        }
    }
    if singular_s3.len() != 6 {
        return Err(tcheck(format!(
            "C1.0 expected six singular S3 points, found {}",
            singular_s3.len()
        )));
    }
    for x1 in 0..7 {
        for x2 in 0..7 {
            for x3 in 0..7 {
                for x4 in 0..7 {
                    let xs = [x1, x2, x3, x4];
                    if s4_value(curve.field(), &xs, 6, 0) != 0 {
                        continue;
                    }
                    s4_zeros += 1;
                    let witnesses = semantic_oracle(&curve, &fibers, &xs, None)?;
                    let torsion = witnesses[0]
                        .points
                        .iter()
                        .filter(|point| matches!(point, Fp2Point::Affine { y, .. } if *y == Fp2::zero()))
                        .count();
                    let expected = witnesses.len() >= 2 || torsion >= 2;
                    let actual = semaev_gradient(&curve, &xs)?
                        .iter()
                        .all(|&derivative| derivative == 0);
                    if actual != expected {
                        return Err(tcheck(format!("C1.0 S4 classifier disagreement at {xs:?}")));
                    }
                }
            }
        }
    }
    Ok(json!({
        "p":7,"a":6,"b":0,"s3_zeros":s3_zeros,"s4_zeros":s4_zeros,
        "singular_s3":singular_s3.into_iter().collect::<Vec<_>>(),
        "classifier_agreement":true,
    }))
}

fn run_c1(
    config: &Config,
    _instance: &Instance,
    curve: &ShortWeierstrass,
    fibers: &[Fiber],
    targets: &[Target],
    tables: &TableSet,
) -> Result<(bool, Value), Box<dyn Error>> {
    if !tables.complete() {
        return Err(message("C1 requires a complete, uncapped A2 table"));
    }
    let mut checked = 0u64;
    let mut singular = 0u64;
    let mut mismatches = Vec::new();
    let mut by_class: BTreeMap<String, (u64, u64)> = BTreeMap::new();
    for (target, table) in targets.iter().zip(&tables.targets) {
        for row in &table.rows {
            let mut xs = row.xs.clone();
            xs.push(target.point.x);
            let gradient = semaev_gradient(curve, &xs)?;
            let gradient_singular = gradient.iter().all(|&derivative| derivative == 0);
            let witnesses = semantic_oracle(
                curve,
                fibers,
                &row.xs,
                Some(AffinePoint {
                    x: target.point.x,
                    y: target.point.y,
                }),
            )?;
            let torsion_coordinates = witnesses[0]
                .points
                .iter()
                .filter(|point| matches!(point, Fp2Point::Affine { y, .. } if *y == Fp2::zero()))
                .count();
            let criterion_singular = witnesses.len() >= 2 || torsion_coordinates >= 2;
            if gradient_singular != criterion_singular {
                let independent: Vec<u64> = (0..xs.len())
                    .map(|coordinate| independent_interpolated_derivative(curve, &xs, coordinate))
                    .collect::<Result<_, _>>()?;
                if independent != gradient {
                    return Err(tcheck("C1 jet and exact interpolated derivatives disagree"));
                }
                mismatches.push(json!({
                    "target":target.id,"xs":xs,"gradient":gradient,
                    "independent_gradient":independent,"r":witnesses.len(),
                    "two_torsion_coordinates":torsion_coordinates,
                }));
            }
            checked += 1;
            singular += u64::from(gradient_singular);
            let entry = by_class
                .entry(format!(
                    "target/{}/class/{}/mixed/{:?}/degenerate/{}/multi-x0/{}",
                    target.class,
                    row.class,
                    row.mixed_kind,
                    row.degenerate,
                    row.torsion >= 2
                ))
                .or_default();
            entry.0 += 1;
            entry.1 += u64::from(gradient_singular);
        }
    }
    if let Some(table) = &tables.homogeneous {
        for row in &table.rows {
            let gradient = semaev_gradient(curve, &row.xs)?;
            let gradient_singular = gradient.iter().all(|&derivative| derivative == 0);
            let witnesses = semantic_oracle(curve, fibers, &row.xs, None)?;
            let torsion_coordinates = witnesses[0]
                .points
                .iter()
                .filter(|point| matches!(point, Fp2Point::Affine { y, .. } if *y == Fp2::zero()))
                .count();
            let criterion_singular = witnesses.len() >= 2 || torsion_coordinates >= 2;
            if gradient_singular != criterion_singular {
                let independent: Vec<u64> = (0..row.xs.len())
                    .map(|coordinate| {
                        independent_interpolated_derivative(curve, &row.xs, coordinate)
                    })
                    .collect::<Result<_, _>>()?;
                if independent != gradient {
                    return Err(tcheck(
                        "C1 homogeneous jet and exact interpolated derivatives disagree",
                    ));
                }
                mismatches.push(json!({
                    "target":null,"xs":row.xs,"gradient":gradient,
                    "independent_gradient":independent,"r":witnesses.len(),
                    "two_torsion_coordinates":torsion_coordinates,
                }));
            }
            checked += 1;
            singular += u64::from(gradient_singular);
            let entry = by_class
                .entry(format!("homogeneous/{}", row.class))
                .or_default();
            entry.0 += 1;
            entry.1 += u64::from(gradient_singular);
        }
    }
    let agreement = mismatches.is_empty();
    Ok((
        agreement,
        json!({
            "m":config.m, "checked":checked, "singular":singular,
            "criterion":"r>=2 or |J|>=2", "agreement":agreement,
            "persistent_disagreements_after_exact_derivative_recheck":mismatches,
            "by_class":by_class.into_iter().map(|(class,(count,singular))| json!({
                "class":class,"count":count,"singular":singular
            })).collect::<Vec<_>>(),
        }),
    ))
}

fn selected(config: &Config, stage: &str) -> bool {
    config.stages.contains(stage)
}

fn blocked_reason(stage: &str) -> &'static str {
    match stage {
        "A1" => "Fp2 Tonelli-Shanks sampling and the sampled direct-sum/projection certificate are not implemented",
        "A2.0" => "the exhaustive two-curve p in {7,11,19,23}, k in {3,4,5} micro-instance sweep is not implemented in the executable (only smaller unit checks are present)",
        "B2" => "sparse multivariate symmetrization and the sampled e-space diagnostic are not implemented",
        "B3" => "the short-form 2-isogeny arm, R0+ control, and subgroup rank-cost comparison are not implemented",
        "B4" => "the witness-retaining D-table, TOST analysis, and crossover accounting are not implemented",
        "B5" => "sign-folded relation-matrix assembly, dense modular elimination, and matched baseline execution are not implemented",
        "C0" => "the complete 10000-sample dual/Zp2 arithmetic and independent derivative cross-check stage is not implemented",
        "C2" => "complete projective ribbon K-lifts over Fp2[epsilon] are not implemented",
        "C3" => "complete projective jet addition and the isogeny differential pullback are not implemented",
        "C4" => "Zp^2 canonical/eight-lift Hensel certificates are not implemented",
        _ => "stage is not implemented",
    }
}

fn command_output(program: &str, args: &[&str]) -> Option<String> {
    Command::new(program)
        .args(args)
        .output()
        .ok()
        .filter(|output| output.status.success())
        .map(|output| String::from_utf8_lossy(&output.stdout).trim().to_string())
}

fn source_evidence(git_commit: &Option<String>) -> Result<Value, Box<dyn Error>> {
    let module = include_str!("../src/cryptanalysis/jets_torsion_twist.rs");
    let example = include_str!("jets_torsion_twist_experiment.rs");
    let cargo_toml = include_str!("../Cargo.toml");
    let protocol =
        include_str!("../../research/jets_torsion_twist_experiments_20261218/PROTOCOL.md");
    let seeds = include_str!("../../research/jets_torsion_twist_experiments_20261218/SEEDS.json");
    let mut entries = vec![
        json!({"path":"suite/src/cryptanalysis/jets_torsion_twist.rs","git_commit":git_commit,
               "blake3":blake3::hash(module.as_bytes()).to_hex().to_string()}),
        json!({"path":"suite/examples/jets_torsion_twist_experiment.rs","git_commit":git_commit,
               "blake3":blake3::hash(example.as_bytes()).to_hex().to_string()}),
        json!({"path":"suite/Cargo.toml","git_commit":git_commit,
               "blake3":blake3::hash(cargo_toml.as_bytes()).to_hex().to_string()}),
        json!({"path":"research/jets_torsion_twist_experiments_20261218/PROTOCOL.md","git_commit":git_commit,
               "blake3":blake3::hash(protocol.as_bytes()).to_hex().to_string()}),
        json!({"path":"research/jets_torsion_twist_experiments_20261218/SEEDS.json","git_commit":git_commit,
               "blake3":blake3::hash(seeds.as_bytes()).to_hex().to_string()}),
    ];
    if Path::new("Cargo.lock").exists() {
        entries.push(json!({"path":"suite/Cargo.lock","git_commit":git_commit,
            "blake3":blake3::hash(&fs::read("Cargo.lock")?).to_hex().to_string()}));
    } else if Path::new("../Cargo.lock").exists() {
        entries.push(json!({"path":"Cargo.lock","git_commit":git_commit,
            "blake3":blake3::hash(&fs::read("../Cargo.lock")?).to_hex().to_string()}));
    }
    Ok(Value::Array(entries))
}

fn run(config: Config) -> Result<(), Box<dyn Error>> {
    fs::create_dir_all(&config.out)?;
    let ledger = Rc::new(RefCell::new(BTreeMap::new()));
    let mut output = Output::default();
    let mut all_records = Vec::new();
    let mut instance_json = Vec::new();
    let mut c10_cache: Option<Value> = None;
    output.event(json!({
        "event":"run-start", "protocol":PROTOCOL_VERSION,
        "implemented_stages":IMPLEMENTED_STAGES,
        "non_protocol_target_count_override":config.target_count_override,
        "m":config.m,
    }))?;

    for id in &config.instances {
        let (instance, curve) = find_instance(id, &config.master, ledger.clone())?;
        if curve.enumerate_points().len() as u64 != instance.n {
            return Err(tcheck("accepted instance order changed on reconstruction"));
        }
        instance_json.push(serde_json::to_value(&instance)?);
        all_records.push(output.stage(
            &config.out,
            id,
            "instance",
            "PASS",
            None,
            serde_json::to_value(&instance)?,
        )?);
        let targets = generate_targets(&config, &instance, &curve, &config.master, ledger.clone())?;
        all_records.push(
            output.stage(
                &config.out,
                id,
                "targets",
                "PASS",
                config
                    .target_count_override
                    .map(|_| "diagnostic target cap; not an official protocol workload".into()),
                json!({"count":targets.len(),"targets":targets}),
            )?,
        );

        let mut fibers = None;
        let mut shared: Option<TableSet> = None;
        let mut filtered: Option<TableSet> = None;
        for stage in ALL_STAGES {
            if !selected(&config, stage) {
                continue;
            }
            match *stage {
                "A0" => {
                    curve.field().reset_counts();
                    let table = build_fibers(&curve)?;
                    let actual_n = 1 + table
                        .iter()
                        .map(|fiber| match fiber.chi {
                            1 => 2u64,
                            0 => 1,
                            _ => 0,
                        })
                        .sum::<u64>();
                    let actual_twist_n = 2 * instance.p + 2 - actual_n;
                    if actual_n != instance.n || actual_twist_n != instance.twist_n {
                        return Err(tcheck("A0 fiber orders do not match the accepted instance"));
                    }
                    let counts: OpCounts = curve.field().counts().into();
                    all_records.push(output.stage(
                        &config.out,
                        id,
                        stage,
                        "PASS",
                        None,
                        json!({"d":-1,"fibers":table.len(),"n":instance.n,"twist_n":instance.twist_n,
                               "fiber_law":"all x checked","op_counts":counts}),
                    )?);
                    fibers = Some(table);
                }
                "A2" | "B1" | "C1" | "A3" if fibers.is_none() => {
                    all_records.push(output.blocked(
                        &config.out,
                        id,
                        stage,
                        "required A0 fiber table is unavailable",
                    )?);
                }
                "A2" => {
                    let tables = enumerate_table_set(
                        &config,
                        &instance,
                        &curve,
                        fibers.as_ref().unwrap(),
                        &targets,
                        BoxFilter::All,
                    )?;
                    let complete = tables.complete();
                    let files = write_relation_files(
                        &config.out.join(id).join(stage),
                        "relations",
                        &tables,
                    )?;
                    let mut planted_recovered = 0u64;
                    let mut planted_total = 0u64;
                    for target in targets.iter().filter(|target| target.class == "planted") {
                        planted_total += 1;
                        let witness = target.witness_xs.as_ref().unwrap();
                        if tables.targets.iter().any(|table| {
                            table.target_id.as_ref() == Some(&target.id)
                                && table.rows.iter().any(|row| row.xs == *witness)
                        }) {
                            planted_recovered += 1;
                        }
                    }
                    if complete && planted_recovered != planted_total {
                        return Err(tcheck(format!(
                            "A2 planted recovery {planted_recovered}/{planted_total} failed"
                        )));
                    }
                    let status = if complete && config.m < 4 {
                        "PASS"
                    } else {
                        "BLOCKED"
                    };
                    let reason = if !complete {
                        Some(
                            "tuple cap exceeded; partial rows are not a relation-yield verdict"
                                .into(),
                        )
                    } else if config.m == 4 {
                        Some("the frozen m=4 projective common-root optimization is not implemented; naive Sylvester rows are diagnostic only".into())
                    } else {
                        None
                    };
                    all_records.push(output.stage(
                        &config.out,
                        id,
                        stage,
                        status,
                        reason,
                        json!({"tables":tables.summaries(),"files":files,
                               "planted_recovered":planted_recovered,"planted_total":planted_total}),
                    )?);
                    shared = Some(tables);
                }
                "B1" => {
                    let tables = enumerate_table_set(
                        &config,
                        &instance,
                        &curve,
                        fibers.as_ref().unwrap(),
                        &targets,
                        BoxFilter::RationalSquares,
                    )?;
                    let complete = tables.complete();
                    let files = write_relation_files(
                        &config.out.join(id).join(stage),
                        "relations",
                        &tables,
                    )?;
                    let mut planted_recovered = 0u64;
                    let mut planted_total = 0u64;
                    let mut by_target_class: BTreeMap<String, (u64, u64)> = BTreeMap::new();
                    for (target, table) in targets.iter().zip(&tables.targets) {
                        let class = by_target_class.entry(target.class.clone()).or_default();
                        class.0 += 1;
                        class.1 += u64::from(table.non_degenerate_zeros != 0);
                        if target.class == "planted" {
                            planted_total += 1;
                            if table
                                .rows
                                .iter()
                                .any(|row| Some(&row.xs) == target.witness_xs.as_ref())
                            {
                                planted_recovered += 1;
                            }
                        }
                    }
                    if complete && planted_recovered != planted_total {
                        return Err(tcheck("B1 filtered planted recovery failed"));
                    }
                    all_records.push(output.stage(
                        &config.out,
                        id,
                        stage,
                        if complete { "PASS" } else { "BLOCKED" },
                        (!complete).then(|| {
                            "tuple cap exceeded; B1 natural yield is unavailable".into()
                        }),
                        json!({"tables":tables.summaries(),"files":files,
                            "planted_recovered":planted_recovered,"planted_total":planted_total,
                            "decomposable_targets_by_class":by_target_class.into_iter().map(
                                |(class,(total,decomposable))| json!({"class":class,"total":total,"decomposable":decomposable})
                            ).collect::<Vec<_>>(),
                            "generic_total_degree_upper_bound":config.m * (1usize << (config.m-1)),
                            "symbolic_total_degree":null,
                            "yield_rule":"non-degenerate semantic zeros only"}),
                    )?);
                    filtered = Some(tables);
                }
                "C1.0" => {
                    if c10_cache.is_none() {
                        c10_cache = Some(run_c10()?);
                    }
                    all_records.push(output.stage(
                        &config.out,
                        id,
                        stage,
                        "PASS",
                        None,
                        c10_cache.clone().unwrap(),
                    )?);
                }
                "C1" => {
                    let Some(tables) = shared.as_ref() else {
                        all_records.push(output.blocked(
                            &config.out,
                            id,
                            stage,
                            "A2 did not produce a shared relation table",
                        )?);
                        continue;
                    };
                    match run_c1(
                        &config,
                        &instance,
                        &curve,
                        fibers.as_ref().unwrap(),
                        &targets,
                        tables,
                    ) {
                        Ok((agreement, data)) => all_records.push(output.stage(
                            &config.out,
                            id,
                            stage,
                            if agreement { "PASS" } else { "NEGATIVE" },
                            (!agreement).then(|| {
                                "C-2' disagreed after exact coordinate-line derivative rechecks"
                                    .into()
                            }),
                            data,
                        )?),
                        Err(error) => all_records.push(output.stage(
                            &config.out,
                            id,
                            stage,
                            "HALT",
                            Some(error.to_string()),
                            json!({}),
                        )?),
                    }
                }
                "A3" => {
                    let Some(shared_tables) = shared.as_ref() else {
                        all_records.push(output.blocked(
                            &config.out,
                            id,
                            stage,
                            "A2 shared table is unavailable",
                        )?);
                        continue;
                    };
                    if !selected(&config, "B1") {
                        let tables = enumerate_table_set(
                            &config,
                            &instance,
                            &curve,
                            fibers.as_ref().unwrap(),
                            &targets,
                            BoxFilter::RationalSquares,
                        )?;
                        filtered = Some(tables);
                    }
                    let rational = enumerate_table(
                        &config,
                        &instance,
                        &curve,
                        fibers.as_ref().unwrap(),
                        None,
                        BoxFilter::RationalSquares,
                    )?;
                    let twist = enumerate_table(
                        &config,
                        &instance,
                        &curve,
                        fibers.as_ref().unwrap(),
                        None,
                        BoxFilter::TwistNonresidues,
                    )?;
                    let shared_hom = shared_tables.homogeneous.as_ref().unwrap();
                    let complete = shared_tables.complete()
                        && rational.completed
                        && twist.completed
                        && filtered.as_ref().is_some_and(TableSet::complete);
                    let shared_e = relation_set(&shared_tables.targets, "pure-E");
                    let filtered_e = filtered
                        .as_ref()
                        .map(|tables| relation_set(&tables.targets, "pure-E"))
                        .unwrap_or_default();
                    let baseline_cost = rational.op_counts.combined_m_plus_s_plus_20i
                        + twist.op_counts.combined_m_plus_s_plus_20i;
                    let baseline_yield = rational.non_degenerate_zeros + twist.non_degenerate_zeros;
                    let shared_cost = shared_hom.op_counts.combined_m_plus_s_plus_20i;
                    let shared_yield =
                        shared_hom.pure_e_non_degenerate + shared_hom.pure_twist_non_degenerate;
                    all_records.push(output.stage(
                        &config.out,
                        id,
                        stage,
                        if complete && config.m < 4 { "PASS" } else { "BLOCKED" },
                        if !complete {
                            Some("capped accounting tables cannot support H_A3/H_A3'".into())
                        } else if config.m == 4 {
                            Some("m=4 accounting is diagnostic until the frozen common-root pipeline is implemented".into())
                        } else {
                            None
                        },
                        json!({
                            "H_A3":"INCONCLUSIVE: panel KILL requires set equality on all four instances",
                            "H_A3_prime":"INCONCLUSIVE: panel gate requires at least three of four instances",
                            "target_pure_e_set_equal":shared_e==filtered_e,
                            "homogeneous":{"shared":shared_hom.summary(),"rational_baseline":rational.summary(),
                                           "twist_baseline":twist.summary()},
                            "homogeneous_shared_yield":shared_yield,
                            "homogeneous_baseline_yield":baseline_yield,
                            "homogeneous_shared_cost":shared_cost,
                            "homogeneous_summed_baseline_cost":baseline_cost,
                            "combined_metric":"M+S+20I; M/S already include inversion exponentiation work",
                        }),
                    )?);
                }
                _ => {
                    all_records.push(output.blocked(
                        &config.out,
                        id,
                        stage,
                        blocked_reason(stage),
                    )?);
                }
            }
        }
    }

    fs::write(
        config.out.join("events.jsonl"),
        output.events.join("\n") + "\n",
    )?;
    let git_commit = command_output("git", &["rev-parse", "HEAD"]);
    let evidence = source_evidence(&git_commit)?;
    fs::write(
        config.out.join("evidence.json"),
        serde_json::to_vec_pretty(&evidence)?,
    )?;
    let replay_stages: Vec<Value> = all_records
        .iter()
        .map(|record| {
            let input_material = serde_json::to_vec(&json!({
                "protocol":PROTOCOL_VERSION,
                "instance":record.instance,
                "stage":record.stage,
                "m":config.m,
            }))
            .unwrap();
            let output_material = serde_json::to_vec(record).unwrap();
            json!({
                "instance":record.instance,
                "stage":record.stage,
                "inputs_hash":blake3::hash(&input_material).to_hex().to_string(),
                "outputs_hash":blake3::hash(&output_material).to_hex().to_string(),
                "counts":record.data.get("op_counts").cloned().unwrap_or(Value::Null),
                "status":record.status,
            })
        })
        .collect();
    let replay = json!({
        "protocol_version":PROTOCOL_VERSION,
        "master_seed":hex::encode(config.master),
        "kdf":"blake3::derive_key",
        "prng":"rand_chacha::ChaCha20Rng; next_u64=8 bytes, next_u32=4 bytes; little-endian integer draws",
        "contexts":ledger.borrow().clone(),
        "rustc":command_output("rustc",&["-V"]),
        "git_commit":git_commit,
        "instances":instance_json,
        "m":config.m,
        "non_protocol_target_count_override":config.target_count_override,
        "max_tuples":config.max_tuples,
        "stages":replay_stages,
        "stage_records":all_records,
        "ordering":"instances CLI order; targets planted/controls/random/arbitrary-x/CLI construction order; sorted x tuples; sign masks lexicographic; BTreeMap JSON keys",
        "resource_usage":null,
        "evidence":evidence,
        "lean_obligations":{
            "L1":"NOT-ATTEMPTED", "L2":"NOT-ATTEMPTED", "L4":"NOT-ATTEMPTED",
            "L5":"NOT-ATTEMPTED", "L6":"NOT-ATTEMPTED", "L7":"NOT-ATTEMPTED",
            "L8":"NOT-ATTEMPTED", "L9":"NOT-ATTEMPTED", "L10":"CITED-NOT-CHECKED-HERE",
            "L11":"NOT-ATTEMPTED", "L12":"NOT-ATTEMPTED"
        },
        "run_status":"BLOCKED: unimplemented stages are recorded individually; no panel verdict is issued"
    });
    let replay_bytes = serde_json::to_vec_pretty(&replay)?;
    fs::write(config.out.join("replay.json"), &replay_bytes)?;
    output.event(json!({
        "event":"run-end", "status":"BLOCKED",
        "replay_blake3":blake3::hash(&replay_bytes).to_hex().to_string(),
        "reason":"partial driver; see per-stage statuses"
    }))?;
    // Include the final run-end event as well.
    fs::write(
        config.out.join("events.jsonl"),
        output.events.join("\n") + "\n",
    )?;
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    match parse_config()? {
        Some(config) => run(config),
        None => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_curve() -> ShortWeierstrass {
        ShortWeierstrass::new(103, 2, 3).unwrap()
    }

    #[test]
    fn generic_s3_matches_corrected_module() {
        let curve = test_curve();
        for x1 in [0, 1, 2, 17, 96] {
            for x2 in [0, 3, 17, 96] {
                for x3 in [0, 4, 17, 96] {
                    assert_eq!(
                        semaev_value(curve.field(), &[x1, x2, x3], curve.a(), curve.b()).unwrap(),
                        curve.semaev_s3_values(x1, x2, x3)
                    );
                }
            }
        }
    }

    #[test]
    fn formal_resultants_keep_projective_degree_drop_zeros() {
        let curve = test_curve();
        // Both formal quadratics lose their leading coefficient. Their common
        // projective root is infinity, corresponding to P1-P1+P3-P3=O.
        assert_eq!(
            s4_value(curve.field(), &[7, 7, 11, 11], curve.a(), curve.b()),
            0
        );
        let fibers = build_fibers(&curve).unwrap();
        assert!(!semantic_oracle(&curve, &fibers, &[7, 7, 11, 11], None)
            .unwrap()
            .is_empty());
    }

    #[test]
    fn s5_zero_has_a_group_witness_on_a_degenerate_tuple() {
        let curve = test_curve();
        let fibers = build_fibers(&curve).unwrap();
        let xs = [7, 7, 11, 11, 13];
        let value = s5_value(curve.field(), &xs, curve.a(), curve.b());
        let witnesses = semantic_oracle(&curve, &fibers, &xs, None).unwrap();
        assert_eq!(value == 0, !witnesses.is_empty());
    }

    #[test]
    fn exhaustive_micro_s3_and_s4_match_semantic_oracle() {
        let curve = ShortWeierstrass::new(7, 6, 0).unwrap();
        let fibers = build_fibers(&curve).unwrap();
        for x1 in 0..7 {
            for x2 in 0..7 {
                for x3 in 0..7 {
                    let xs = [x1, x2, x3];
                    assert_eq!(
                        semaev_value(curve.field(), &xs, 6, 0).unwrap() == 0,
                        !semantic_oracle(&curve, &fibers, &xs, None)
                            .unwrap()
                            .is_empty(),
                        "S3 at {xs:?}"
                    );
                }
            }
        }
        for x1 in 0..7 {
            for x2 in 0..7 {
                for x3 in 0..7 {
                    for x4 in 0..7 {
                        let xs = [x1, x2, x3, x4];
                        assert_eq!(
                            s4_value(curve.field(), &xs, 6, 0) == 0,
                            !semantic_oracle(&curve, &fibers, &xs, None)
                                .unwrap()
                                .is_empty(),
                            "S4 at {xs:?}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn exhaustive_micro_s5_matches_semantic_oracle() {
        let curve = ShortWeierstrass::new(7, 6, 0).unwrap();
        let fibers = build_fibers(&curve).unwrap();
        for x1 in 0..7 {
            for x2 in 0..7 {
                for x3 in 0..7 {
                    for x4 in 0..7 {
                        for x5 in 0..7 {
                            let xs = [x1, x2, x3, x4, x5];
                            assert_eq!(
                                s5_value(curve.field(), &xs, 6, 0) == 0,
                                !semantic_oracle(&curve, &fibers, &xs, None)
                                    .unwrap()
                                    .is_empty(),
                                "S5 at {xs:?}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn c1_micro_classifier_checks_s3_and_s4() {
        let curve = ShortWeierstrass::new(7, 6, 0).unwrap();
        let fibers = build_fibers(&curve).unwrap();
        let mut singular_s3 = 0usize;
        for x1 in 0..7 {
            for x2 in 0..7 {
                for x3 in 0..7 {
                    let xs = [x1, x2, x3];
                    if semaev_value(curve.field(), &xs, 6, 0).unwrap() != 0 {
                        continue;
                    }
                    let witnesses = semantic_oracle(&curve, &fibers, &xs, None).unwrap();
                    let torsion = witnesses[0]
                        .points
                        .iter()
                        .filter(|point| matches!(point, Fp2Point::Affine { y, .. } if *y == Fp2::zero()))
                        .count();
                    let expected = witnesses.len() >= 2 || torsion >= 2;
                    let actual = semaev_gradient(&curve, &xs)
                        .unwrap()
                        .iter()
                        .all(|&derivative| derivative == 0);
                    assert_eq!(actual, expected, "S3 C-2' at {xs:?}");
                    singular_s3 += usize::from(actual);
                    let mut sorted = xs;
                    sorted.sort_unstable();
                    assert_eq!(actual, sorted == [0, 1, 6]);
                }
            }
        }
        assert_eq!(singular_s3, 6);
        for x1 in 0..7 {
            for x2 in 0..7 {
                for x3 in 0..7 {
                    for x4 in 0..7 {
                        let xs = [x1, x2, x3, x4];
                        if s4_value(curve.field(), &xs, 6, 0) != 0 {
                            continue;
                        }
                        let witnesses = semantic_oracle(&curve, &fibers, &xs, None).unwrap();
                        let torsion = witnesses[0]
                            .points
                            .iter()
                            .filter(|point| matches!(point, Fp2Point::Affine { y, .. } if *y == Fp2::zero()))
                            .count();
                        let expected = witnesses.len() >= 2 || torsion >= 2;
                        let actual = semaev_gradient(&curve, &xs)
                            .unwrap()
                            .iter()
                            .all(|&derivative| derivative == 0);
                        assert_eq!(actual, expected, "S4 C-2' at {xs:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn s4_and_s5_jets_match_exact_coordinate_line_derivatives() {
        let curve = test_curve();
        for xs in [vec![3, 17, 80, 9], vec![3, 17, 80, 9, 22]] {
            let gradient = semaev_gradient(&curve, &xs).unwrap();
            for coordinate in 0..xs.len() {
                assert_eq!(
                    gradient[coordinate],
                    independent_interpolated_derivative(&curve, &xs, coordinate).unwrap(),
                    "coordinate {coordinate} of {xs:?}"
                );
            }
        }
    }

    #[test]
    fn s3_jets_match_independent_coordinate_derivatives() {
        let curve = test_curve();
        let xs = [3, 17, 80];
        let gradient = semaev_gradient(&curve, &xs).unwrap();
        let fp = curve.field();
        for coordinate in 0..3 {
            let mut plus = xs;
            let mut minus = xs;
            plus[coordinate] = fp.add(plus[coordinate], 1);
            minus[coordinate] = fp.sub(minus[coordinate], 1);
            let numerator = fp.sub(
                semaev_value(fp, &plus, curve.a(), curve.b()).unwrap(),
                semaev_value(fp, &minus, curve.a(), curve.b()).unwrap(),
            );
            let central = fp.mul(numerator, fp.inverse(2).unwrap());
            // Exact for S3 along a coordinate line, but not used for S4/S5.
            assert_eq!(gradient[coordinate], central);
        }
    }

    #[test]
    fn target_oracle_includes_target_and_both_target_signs() {
        let curve = ShortWeierstrass::new(263, 44, 225).unwrap();
        let fibers = build_fibers(&curve).unwrap();
        let target = AffinePoint { x: 114, y: 154 };
        let witnesses = semantic_oracle(&curve, &fibers, &[0, 8, 31], Some(target)).unwrap();
        assert!(!witnesses.is_empty());
        assert!(witnesses.iter().any(|witness| {
            witness.signs == vec![1, 1, 1, 1]
                && witness.rational_sum == Fp2Point::Infinity
                && witness.twist_sum == Fp2Point::Infinity
        }));
    }

    #[test]
    fn protocol_rng_replays_and_counts_rejections() {
        let master = parse_hex_seed(MASTER_HEX).unwrap();
        let run = || {
            let ledger = Rc::new(RefCell::new(BTreeMap::new()));
            let mut rng = ProtocolRng::new(
                &master,
                "common/instance-search/test".into(),
                ledger.clone(),
            );
            let values: Vec<u64> = (0..20).map(|_| rng.below(257)).collect();
            let contexts = ledger.borrow().clone();
            (values, rng.bytes, contexts)
        };
        assert_eq!(run(), run());
    }
}
