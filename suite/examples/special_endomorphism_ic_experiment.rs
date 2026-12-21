//! SEF-IC/v1.3 driver infrastructure and deterministic toy A/B build checks.
//!
//! This is an experiment driver, not a benchmark.  It emits raw operation
//! ledgers and integer W40/W60/W100 values with probes; roots are charged in
//! place.  C/Fp3, rho/GLV, R0, unavailable/null panels, and the complete
//! six-target endpoint are reported BLOCKED rather than silently approximated.
//!
//! Run `toy-a`, `toy-b`, or `verify <jsonl>`.  Toy instances are exhaustive,
//! deterministic public instances and are not claimed to be the frozen 32-bit
//! instances.  A 32-byte secret in SEFIC_PLANTED_SECRET enables two planted
//! targets; the public experiment master is rejected for this purpose.

use cryptanalysis_suite::cryptanalysis::special_endomorphism_ic::{
    cornacchia_j0, cornacchia_j1728, find_certified_j0_curve, find_certified_j1728_curve,
    find_unavailable_a_curve, find_unavailable_b_curve, is_prime_u64, AffinePoint,
    CoordinateTarget, EndomorphismEigenvalue, FieldOpCounts, Fp3AffinePoint, Fp3Element,
    GroupOpCounts, LinearRelation, RelationTerm, ShortWeierstrass, ShortWeierstrassFp3,
    SpecialEndomorphism,
};
use rand::{RngCore, SeedableRng};
use rand_chacha::ChaCha20Rng;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;

const PUBLIC_MASTER_HEX: &str = "7a3e9c1d5b2f8e0a4c6d2b9f1e3a7c5d0b8f6e2a9c4d1b7e3f5a0c8d2e6b4f9a";
const SEED_CONTEXT: &str = "experiment-seeds/v1.3";
const PROTOCOL_LABEL: &str = "SEF-IC/v1.3";
const WALK_BRANCHES: usize = 32;
const RESTART_STEPS: usize = 1 << 16;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
enum Mechanism {
    A,
    B,
}

impl Mechanism {
    fn context_name(self) -> &'static str {
        match self {
            Self::A => "A",
            Self::B => "B",
        }
    }

    fn orbit_size(self) -> usize {
        match self {
            Self::A => 3,
            Self::B => 2,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
enum Arm {
    R0,
    Nf,
    Oc,
    Oi,
    T,
    Rnd,
}

impl Arm {
    fn name(self) -> &'static str {
        match self {
            Self::R0 => "R0",
            Self::Nf => "NF",
            Self::Oc => "OC",
            Self::Oi => "OI",
            Self::T => "T",
            Self::Rnd => "Rnd",
        }
    }

    fn folded(self) -> bool {
        matches!(self, Self::Oi | Self::T)
    }

    fn is_r0(self) -> bool {
        matches!(self, Self::R0)
    }
}

/// Portable peak resident set size in bytes via `getrusage(RUSAGE_SELF)`.
fn peak_rss_bytes() -> u64 {
    unsafe {
        let mut usage: libc::rusage = std::mem::zeroed();
        if libc::getrusage(libc::RUSAGE_SELF, &mut usage) == 0 {
            #[cfg(target_os = "macos")]
            {
                usage.ru_maxrss as u64
            }
            #[cfg(not(target_os = "macos"))]
            {
                (usage.ru_maxrss as u64).saturating_mul(1024)
            }
        } else {
            0
        }
    }
}

#[derive(Clone)]
struct FrozenStream {
    rng: ChaCha20Rng,
    context: String,
    bytes_consumed: u64,
    draws: u64,
    candidates: u64,
    mod_rejections: u64,
}

impl FrozenStream {
    fn new(master: &[u8; 32], context: String) -> Self {
        let key = blake3::derive_key(&format!("{SEED_CONTEXT} {context}"), master);
        Self {
            rng: ChaCha20Rng::from_seed(key),
            context,
            bytes_consumed: 0,
            draws: 0,
            candidates: 0,
            mod_rejections: 0,
        }
    }

    fn next_u64(&mut self) -> u64 {
        self.bytes_consumed += 8;
        self.draws += 1;
        self.rng.next_u64()
    }

    fn fill_bytes(&mut self, output: &mut [u8]) {
        for chunk in output.chunks_mut(8) {
            let bytes = self.next_u64().to_le_bytes();
            chunk.copy_from_slice(&bytes[..chunk.len()]);
            self.candidates += 1;
        }
    }

    fn below(&mut self, bound: u64) -> Option<u64> {
        if bound == 0 {
            return None;
        }
        self.candidates += 1;
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let value = self.next_u64();
            if value >= threshold {
                return Some(value % bound);
            }
            self.mod_rejections += 1;
        }
    }

    fn receipt(&self) -> Value {
        json!({
            "context": self.context,
            "draws": self.draws,
            "bytes": self.bytes_consumed,
            "stream_bytes": self.bytes_consumed,
            "candidates": self.candidates,
            "mod_rejections": self.mod_rejections,
            "invariant": "draws = candidates + mod_rejections",
            "invariant_ok": self.draws == self.candidates + self.mod_rejections,
        })
    }
}

fn public_stream(context: String) -> FrozenStream {
    FrozenStream::new(&public_master(), context)
}

fn coordinate_json(coordinate: CoordinateTarget) -> Value {
    json!({"x": coordinate.x, "y": coordinate.y})
}

fn point_json(point: AffinePoint) -> Value {
    match point {
        AffinePoint::Infinity => Value::Null,
        AffinePoint::Affine(coordinate) => coordinate_json(coordinate),
    }
}

fn holdout_json(holdout: &Holdout) -> Value {
    json!({
        "kind": holdout.kind,
        "target": coordinate_json(holdout.target),
        "commitment": holdout.commitment,
    })
}

fn encode_string(output: &mut Vec<u8>, value: &str) {
    output.extend_from_slice(&(value.len() as u32).to_le_bytes());
    output.extend_from_slice(value.as_bytes());
}

fn encode_fp(output: &mut Vec<u8>, value: u64) {
    output.extend_from_slice(&(value as u32).to_le_bytes());
}

fn encode_point(output: &mut Vec<u8>, point: AffinePoint) {
    match point {
        AffinePoint::Infinity => output.push(0),
        AffinePoint::Affine(coordinates) => {
            output.push(1);
            encode_fp(output, coordinates.x);
            encode_fp(output, coordinates.y);
        }
    }
}

fn instance_digest(instance: &PublicInstance) -> [u8; 32] {
    let mut bytes = b"sefic-inst/v1.3".to_vec();
    for value in [instance.curve.field.p, instance.curve.a, instance.curve.b] {
        encode_fp(&mut bytes, value);
    }
    bytes.extend_from_slice(&instance.n.to_le_bytes());
    bytes.extend_from_slice(&instance.h.to_le_bytes());
    encode_point(&mut bytes, AffinePoint::Affine(instance.generator));
    match instance.endomorphism {
        SpecialEndomorphism::J0 { zeta3, .. } => encode_fp(&mut bytes, zeta3),
        SpecialEndomorphism::J1728 { i, .. } => encode_fp(&mut bytes, i),
    }
    bytes.extend_from_slice(&instance.eigenvalue.lambda.to_le_bytes());
    *blake3::hash(&bytes).as_bytes()
}

fn base_digest(instance: &PublicInstance, arm: Arm, base: &FactorBase) -> [u8; 32] {
    let mut bytes = b"sefic-base/v1.3".to_vec();
    bytes.extend_from_slice(&instance_digest(instance));
    encode_string(&mut bytes, arm.name());
    for &point in &base.points {
        encode_point(&mut bytes, point);
    }
    *blake3::hash(&bytes).as_bytes()
}

fn normalize_row(row: &[u64], modulus: u64) -> Result<Option<Vec<u64>>, String> {
    let columns = row.len().saturating_sub(1);
    let Some((_, &pivot)) = row[..columns]
        .iter()
        .enumerate()
        .find(|(_, &value)| value != 0)
    else {
        if row[columns] == 0 {
            return Ok(None);
        }
        return Err("inconsistent zero-coefficient row".into());
    };
    let inverse = mod_pow(pivot, modulus - 2, modulus);
    Ok(Some(
        row.iter()
            .map(|&value| mul_mod(value, inverse, modulus))
            .collect(),
    ))
}

fn row_id_v13(
    instance: &PublicInstance,
    arm: Arm,
    base: &FactorBase,
    normalized: &[u64],
) -> [u8; 32] {
    let columns = normalized.len() - 1;
    let mut bytes = b"sefic-row/v1.3".to_vec();
    encode_string(&mut bytes, instance.mechanism.context_name());
    bytes.extend_from_slice(&instance_digest(instance));
    encode_string(&mut bytes, arm.name());
    bytes.extend_from_slice(&base_digest(instance, arm, base));
    bytes.extend_from_slice(&(columns as u32).to_le_bytes());
    bytes.extend_from_slice(&instance.n.to_le_bytes());
    let nonzero: Vec<_> = normalized[..columns]
        .iter()
        .enumerate()
        .filter(|(_, &value)| value != 0)
        .collect();
    bytes.extend_from_slice(&(nonzero.len() as u32).to_le_bytes());
    for (index, &value) in nonzero {
        bytes.extend_from_slice(&(index as u32).to_le_bytes());
        bytes.extend_from_slice(&value.to_le_bytes());
    }
    bytes.extend_from_slice(&normalized[columns].to_le_bytes());
    *blake3::hash(&bytes).as_bytes()
}

fn witness_hash_v13(row_id: &[u8; 32], hit: &RelationHit, walk: u64, step: u64) -> [u8; 32] {
    let mut bytes = b"sefic-witness/v1.3".to_vec();
    bytes.extend_from_slice(row_id);
    bytes.extend_from_slice(&walk.to_le_bytes());
    bytes.extend_from_slice(&step.to_le_bytes());
    encode_point(&mut bytes, hit.current);
    bytes.extend_from_slice(&(hit.entry_index as u32).to_le_bytes());
    bytes.extend_from_slice(&0_u32.to_le_bytes());
    bytes.push(1); // signed-sum epsilon is resolved into the geometric witness
    bytes.extend_from_slice(&(hit.probe as u64).to_le_bytes());
    bytes.extend_from_slice(&(hit.power as u64).to_le_bytes());
    bytes.push(if hit.sign == 1 { 1 } else { 0 });
    *blake3::hash(&bytes).as_bytes()
}

fn public_master() -> [u8; 32] {
    decode_32(PUBLIC_MASTER_HEX).expect("valid frozen public master")
}

fn decode_32(text: &str) -> Result<[u8; 32], String> {
    let bytes = hex::decode(text).map_err(|e| e.to_string())?;
    bytes
        .try_into()
        .map_err(|_| "expected exactly 32 bytes".to_string())
}

#[derive(Clone, Debug)]
struct PlantedCommitment {
    target: CoordinateTarget,
    commitment: String,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct PlantedReveal {
    scalar: u64,
    blinding_hex: String,
    commitment: String,
}

/// The only interface that creates planted scalars.  It never accepts the
/// public experiment master, and the reveal is a separate, explicit action.
struct SecretPlantedGenerator {
    plant_stream: FrozenStream,
    reveal_stream: FrozenStream,
}

fn sample_planted(
    stream: &mut FrozenStream,
    instance: &mut PublicInstance,
    base_excluded: &BTreeSet<u64>,
    accepted: &mut BTreeSet<u64>,
) -> Result<(u64, CoordinateTarget), String> {
    loop {
        let scalar = stream.below(instance.n).ok_or("zero subgroup order")?;
        let point = instance
            .curve
            .scalar_mul(AffinePoint::Affine(instance.generator), scalar);
        let rejected = scalar == 0
            || point.coordinates().is_some_and(|target| {
                target.x == instance.generator.x
                    || accepted.contains(&target.x)
                    || base_excluded.contains(&target.x)
            });
        if rejected {
            continue;
        }
        let target = point
            .coordinates()
            .ok_or("nonzero planted scalar produced infinity")?;
        accepted.insert(target.x);
        return Ok((scalar, target));
    }
}

impl SecretPlantedGenerator {
    fn new(secret: [u8; 32], context: String) -> Result<Self, String> {
        if secret == public_master() {
            return Err("public experiment master must not seal planted scalars".into());
        }
        let plant_stream = FrozenStream::new(&secret, context);
        Ok(Self {
            reveal_stream: plant_stream.clone(),
            plant_stream,
        })
    }

    fn plant(
        &mut self,
        instance: &mut PublicInstance,
        index: usize,
        base_excluded: &BTreeSet<u64>,
        accepted: &mut BTreeSet<u64>,
    ) -> Result<PlantedCommitment, String> {
        let (scalar, target) =
            sample_planted(&mut self.plant_stream, instance, base_excluded, accepted)?;
        let mut blinding = [0_u8; 32];
        self.plant_stream.fill_bytes(&mut blinding);
        let mut committed = Vec::with_capacity(64);
        committed.extend_from_slice(&scalar.to_le_bytes());
        committed.extend_from_slice(&[0_u8; 24]);
        committed.extend_from_slice(&blinding);
        let commitment = blake3::hash(&committed).to_hex().to_string();
        let _ = index; // Sequential positions in one withheld stream are distinct.
        Ok(PlantedCommitment { target, commitment })
    }

    fn reveal(
        &mut self,
        instance: &PublicInstance,
        commitment: &PlantedCommitment,
        base_excluded: &BTreeSet<u64>,
        accepted: &mut BTreeSet<u64>,
    ) -> Result<PlantedReveal, String> {
        // This driver reveals by regenerating the secret stream only after the
        // output freeze.  A production runner should persist the sealed secret
        // envelope; no secret value is ever placed in the solver input.
        let mut replay_instance = instance.clone();
        let (scalar, target) = sample_planted(
            &mut self.reveal_stream,
            &mut replay_instance,
            base_excluded,
            accepted,
        )?;
        if target != commitment.target {
            return Err("planted replay target mismatch".into());
        }
        let mut blinding = [0_u8; 32];
        self.reveal_stream.fill_bytes(&mut blinding);
        let mut committed = Vec::with_capacity(64);
        committed.extend_from_slice(&scalar.to_le_bytes());
        committed.extend_from_slice(&[0_u8; 24]);
        committed.extend_from_slice(&blinding);
        let actual = blake3::hash(&committed).to_hex().to_string();
        if actual != commitment.commitment {
            return Err("planted reveal does not match commitment".into());
        }
        Ok(PlantedReveal {
            scalar,
            blinding_hex: hex::encode(blinding),
            commitment: actual,
        })
    }
}

#[derive(Clone, Debug)]
struct PublicInstance {
    mechanism: Mechanism,
    curve: ShortWeierstrass,
    n: u64,
    h: u64,
    generator: CoordinateTarget,
    endomorphism: SpecialEndomorphism,
    eigenvalue: EndomorphismEigenvalue,
}

impl PublicInstance {
    fn new(
        mechanism: Mechanism,
        mut curve: ShortWeierstrass,
        n: u64,
        h: u64,
        generator: CoordinateTarget,
    ) -> Result<Self, String> {
        if !is_prime_u64(n) || n <= 3 || h == 0 || gcd(n, h) != 1 {
            return Err("n must be prime >3 and coprime to nonzero h".into());
        }
        let g = curve
            .point_from_coordinates(generator)
            .map_err(|e| e.to_string())?;
        if g == AffinePoint::Infinity || curve.scalar_mul(g, n) != AffinePoint::Infinity {
            return Err("generator does not have the claimed prime order".into());
        }
        let endomorphism = SpecialEndomorphism::for_curve(&curve).map_err(|e| e.to_string())?;
        match (mechanism, endomorphism) {
            (Mechanism::A, SpecialEndomorphism::J0 { .. })
            | (Mechanism::B, SpecialEndomorphism::J1728 { .. }) => {}
            _ => return Err("mechanism and curve model disagree".into()),
        }
        let eigenvalue = determine_eigenvalue(&mut curve, endomorphism, generator, n)?;
        Ok(Self {
            mechanism,
            curve,
            n,
            h,
            generator,
            endomorphism,
            eigenvalue,
        })
    }

    fn receipt(&self) -> Value {
        let mut curve = self.curve.clone();
        let eigen_image = curve
            .apply_endomorphism(&self.endomorphism, AffinePoint::Affine(self.generator))
            .ok()
            .and_then(AffinePoint::coordinates)
            .expect("certified eigenvalue image");
        let special = match self.endomorphism {
            SpecialEndomorphism::J0 { zeta3, .. } => json!({"zeta": zeta3}),
            SpecialEndomorphism::J1728 { i, .. } => json!({"i": i}),
        };
        let hasse_unique = (self.n as u128) * (self.n as u128) > 16 * self.curve.field.p as u128;
        json!({
            "mechanism": self.mechanism.context_name(),
            "p": self.curve.field.p,
            "a": self.curve.a,
            "b": self.curve.b,
            "subgroup_order": self.n,
            "cofactor": self.h,
            "generator": coordinate_json(self.generator),
            "lambda": self.eigenvalue.lambda,
            "eigen_image": coordinate_json(eigen_image),
            "special": special,
            "generator_order_certified": true,
            "toy": true,
            "hasse_unique": hasse_unique,
            "count_method": "exhaustive_legendre",
            "full_count": self.n * self.h,
            "order_uniqueness": if hasse_unique { "Hasse unique multiple" } else { "uniqueness not used" },
            "inst_digest": hex::encode(instance_digest(self)),
        })
    }
}

fn determine_eigenvalue(
    curve: &mut ShortWeierstrass,
    endomorphism: SpecialEndomorphism,
    generator: CoordinateTarget,
    n: u64,
) -> Result<EndomorphismEigenvalue, String> {
    let image = curve
        .apply_endomorphism(&endomorphism, AffinePoint::Affine(generator))
        .map_err(|e| e.to_string())?;
    let mut field =
        cryptanalysis_suite::cryptanalysis::special_endomorphism_ic::CountedField::new(n)
            .map_err(|e| e.to_string())?;
    let discriminant = match endomorphism {
        SpecialEndomorphism::J0 { .. } => field.sub(0, 3),
        // mu^2 + 1 = 0 has roots +/-sqrt(-1).  Taking sqrt(-4)
        // without the quadratic formula's division by two gives wrong candidates.
        SpecialEndomorphism::J1728 { .. } => field.sub(0, 1),
    };
    let root = field
        .sqrt(discriminant)
        .ok_or("characteristic root absent")?;
    let candidates = match endomorphism {
        SpecialEndomorphism::J0 { .. } => {
            let inv2 = field.inv(2).ok_or("two not invertible")?;
            let minus_one = field.sub(0, 1);
            let plus_root = field.add(minus_one, root);
            let minus_root = field.sub(minus_one, root);
            vec![field.mul(plus_root, inv2), field.mul(minus_root, inv2)]
        }
        SpecialEndomorphism::J1728 { .. } => vec![root, field.neg(root)],
    };
    for lambda in candidates {
        if curve.scalar_mul(AffinePoint::Affine(generator), lambda) == image {
            let answer = EndomorphismEigenvalue { lambda, modulus: n };
            if curve.verify_endomorphism_eigenvalue(&endomorphism, generator, answer) {
                return Ok(answer);
            }
        }
    }
    Err("no characteristic root passes the generator check".into())
}

fn exhaustive_order(curve: &mut ShortWeierstrass) -> u64 {
    let mut order = 1_u64;
    for x in 0..curve.field.p {
        let rhs = curve.rhs(x);
        if rhs == 0 {
            order += 1;
        } else if curve.field.sqrt(rhs).is_some() {
            order += 2;
        }
    }
    order
}

fn first_generator(curve: &mut ShortWeierstrass, n: u64, h: u64) -> Option<CoordinateTarget> {
    for x in 0..curve.field.p {
        if let Some(point) = curve.lift_x(x) {
            let g = curve.scalar_mul(point, h);
            if g != AffinePoint::Infinity && curve.scalar_mul(g, n) == AffinePoint::Infinity {
                return g.coordinates();
            }
        }
    }
    None
}

/// Deterministic public toy instance, with the full curve order exhaustively
/// certified.  This intentionally does not pretend to implement Cornacchia or
/// the frozen 32-bit instance search.
#[cfg(test)]
fn toy_instance(mechanism: Mechanism) -> Result<PublicInstance, String> {
    let mut stream = public_stream(format!("{}/shared/0/inst/0", mechanism.context_name()));
    toy_instance_with_stream(mechanism, &mut stream)
}

fn toy_instance_with_stream(
    mechanism: Mechanism,
    stream: &mut FrozenStream,
) -> Result<PublicInstance, String> {
    for p in 5..256 {
        if !is_prime_u64(p)
            || (mechanism == Mechanism::A && p % 3 != 1)
            || (mechanism == Mechanism::B && p % 4 != 1)
        {
            continue;
        }
        let offset = stream.below(p - 1).ok_or("zero coefficient range")? + 1;
        for coefficient_index in 0..p - 1 {
            let coefficient = (offset + coefficient_index - 1) % (p - 1) + 1;
            let (a, b) = match mechanism {
                Mechanism::A => (0, coefficient),
                Mechanism::B => (coefficient, 0),
            };
            let Ok(mut curve) = ShortWeierstrass::new(p, a, b) else {
                continue;
            };
            let order = exhaustive_order(&mut curve);
            let (n, h) = match mechanism {
                Mechanism::A if is_prime_u64(order) && order > 3 => (order, 1),
                Mechanism::B if order >= 22 && order % 2 == 0 && is_prime_u64(order / 2) => {
                    // At least four non-exceptional x-classes are needed for
                    // the N=4 v1.2 regression (n>=11).
                    (order / 2, 2)
                }
                _ => continue,
            };
            if mechanism == Mechanism::B && p == 17 && coefficient != 3 {
                continue;
            }
            if mechanism == Mechanism::B {
                let mut field = curve.field.clone();
                let minus_a = field.sub(0, a);
                if field.sqrt(minus_a).is_some() {
                    continue;
                }
            }
            if mechanism == Mechanism::A {
                let usable = (1..p).filter(|&x| curve.lift_x(x).is_some()).count();
                if usable < 6 {
                    continue;
                }
            }
            if let Some(generator) = first_generator(&mut curve, n, h) {
                return PublicInstance::new(mechanism, curve, n, h, generator);
            }
        }
    }
    Err("no deterministic toy instance below p=256".into())
}

#[derive(Clone, Debug)]
struct FactorBase {
    points: Vec<AffinePoint>,
}

impl FactorBase {
    fn deterministic(
        instance: &mut PublicInstance,
        size: usize,
        stream: &mut FrozenStream,
    ) -> Result<(Self, Value), String> {
        Self::deterministic_impl(instance, size, stream, false)
    }

    fn deterministic_closed(
        instance: &mut PublicInstance,
        size: usize,
        stream: &mut FrozenStream,
    ) -> Result<(Self, Value), String> {
        Self::deterministic_impl(instance, size, stream, true)
    }

    fn deterministic_impl(
        instance: &mut PublicInstance,
        size: usize,
        stream: &mut FrozenStream,
        orbit_closed: bool,
    ) -> Result<(Self, Value), String> {
        let p = instance.curve.field.p;
        let mut points = Vec::with_capacity(size);
        let mut seen = BTreeSet::new();
        let mut rejected = 0_u64;
        let mut accepted_seeds = 0_u64;
        let attempts_cap = size.saturating_mul(1000).saturating_add(1000);
        for _ in 0..attempts_cap {
            let x = stream.below(p).ok_or("zero field modulus")?;
            if x == 0 || seen.contains(&x) {
                rejected += 1;
                continue;
            }
            let candidate_xs = if orbit_closed {
                instance
                    .curve
                    .x_orbit(&instance.endomorphism, x)
                    .map_err(|error| error.to_string())?
                    .members
            } else {
                vec![x]
            };
            if points.len() + candidate_xs.len() > size
                || candidate_xs
                    .iter()
                    .any(|&member| member == 0 || seen.contains(&member))
            {
                rejected += 1;
                continue;
            }
            let mut accepted = Vec::with_capacity(candidate_xs.len());
            let mut valid = true;
            for member in candidate_xs {
                let Some(point) = instance.curve.lift_x(member) else {
                    valid = false;
                    break;
                };
                // Accepted v1.2 prime-field bases are subgroup-native.  Besides
                // defining e_i=log_P(P_i), this excludes 2/3-torsion sum outputs
                // from the diagonal entry action (notably B's fixed x=0 entries).
                if instance.curve.scalar_mul(point, instance.n) != AffinePoint::Infinity {
                    valid = false;
                    break;
                }
                let c = point.coordinates().ok_or("infinity has no x")?;
                if c.y == 0 {
                    valid = false;
                    break;
                }
                let neg_y = instance.curve.field.neg(c.y);
                accepted.push(AffinePoint::affine(c.x, c.y.min(neg_y)));
            }
            if !valid {
                rejected += 1;
                continue;
            }
            accepted_seeds += 1;
            for canonical in accepted {
                seen.insert(canonical.coordinates().expect("affine").x);
                points.push(canonical);
            }
            if points.len() == size {
                points.sort_by_key(|point| point.coordinates().expect("affine").x);
                let accepted = if orbit_closed {
                    accepted_seeds
                } else {
                    points.len() as u64
                };
                let closure_added = points.len() as u64 - accepted;
                if stream.candidates != accepted + rejected {
                    return Err("base candidate identity violated".into());
                }
                let accepted_points = points.len();
                return Ok((
                    Self { points },
                    json!({
                        "construction": if orbit_closed { "orbit_closure" } else { "stream_rejection" },
                        "accepted": accepted,
                        "accepted_points": accepted_points,
                        "closure_added": closure_added,
                        "rejected_candidates": rejected,
                        "rejected_by_reason": {"construction": rejected},
                        "x_classes": accepted_points,
                        "G_membership_checks": accepted_points,
                    }),
                ));
            }
        }
        Err(format!("could not construct base of size {size}"))
    }

    fn len(&self) -> usize {
        self.points.len()
    }
}

#[derive(Clone, Debug)]
struct PairEntry {
    output: AffinePoint,
    raw_terms: Vec<(AffinePoint, i64)>,
    row: Vec<u64>,
    x_key: Option<u64>,
}

#[derive(Clone, Debug)]
struct PairTable {
    entries: Vec<PairEntry>,
    by_x: BTreeMap<u64, Vec<usize>>,
    by_point: BTreeMap<CoordinateTarget, Vec<usize>>,
    unknowns: usize,
    expected_entries: usize,
    duplicates_removed: usize,
    fixed_entry_count: usize,
    one_unknown_pair: usize,
    one_unknown_doubling: usize,
}

/// R0 full-point enumeration: `2N` signed base unknowns `{P_0..P_{N-1}, -P_0..-P_{N-1}}`
/// and `2 N^2` raw full-point pair entries (`4` per unordered pair `i < j`, `2` per doubling),
/// indexed by full affine point `(x, y)` without negation folding.
fn r0_entries(curve: &mut ShortWeierstrass, base: &FactorBase) -> Vec<PairEntry> {
    let mut entries = Vec::with_capacity(2 * base.len() * base.len());
    for (i, &left) in base.points.iter().enumerate() {
        let neg_left = curve.neg(left);
        let d_pos = curve.double(left);
        let d_neg = curve.neg(d_pos);
        entries.push(PairEntry {
            output: d_pos,
            raw_terms: vec![(left, 2)],
            row: Vec::new(),
            x_key: None,
        });
        entries.push(PairEntry {
            output: d_neg,
            raw_terms: vec![(neg_left, 2)],
            row: Vec::new(),
            x_key: None,
        });
        for &right in &base.points[i + 1..] {
            let neg_right = curve.neg(right);
            let s_pp = curve.add(left, right);
            let s_pm = curve.add(left, neg_right);
            let s_mp = curve.neg(s_pm);
            let s_mm = curve.neg(s_pp);
            entries.push(PairEntry {
                output: s_pp,
                raw_terms: vec![(left, 1), (right, 1)],
                row: Vec::new(),
                x_key: None,
            });
            entries.push(PairEntry {
                output: s_pm,
                raw_terms: vec![(left, 1), (neg_right, 1)],
                row: Vec::new(),
                x_key: None,
            });
            entries.push(PairEntry {
                output: s_mp,
                raw_terms: vec![(neg_left, 1), (right, 1)],
                row: Vec::new(),
                x_key: None,
            });
            entries.push(PairEntry {
                output: s_mm,
                raw_terms: vec![(neg_left, 1), (neg_right, 1)],
                row: Vec::new(),
                x_key: None,
            });
        }
    }
    entries
}

fn nf_entries(curve: &mut ShortWeierstrass, base: &FactorBase) -> Vec<PairEntry> {
    let mut entries = Vec::with_capacity(base.len() * base.len());
    for (i, &left) in base.points.iter().enumerate() {
        let doubled = curve.double(left);
        entries.push(PairEntry {
            output: doubled,
            raw_terms: vec![(left, 2)],
            row: Vec::new(),
            x_key: None,
        });
        for &right in &base.points[i + 1..] {
            let sum = curve.add(left, right);
            entries.push(PairEntry {
                output: sum,
                raw_terms: vec![(left, 1), (right, 1)],
                row: Vec::new(),
                x_key: None,
            });
            let negative_right = curve.neg(right);
            let difference = curve.add(left, negative_right);
            entries.push(PairEntry {
                output: difference,
                raw_terms: vec![(left, 1), (right, -1)],
                row: Vec::new(),
                x_key: None,
            });
        }
    }
    entries
}

fn apply_power(
    curve: &mut ShortWeierstrass,
    endomorphism: SpecialEndomorphism,
    point: AffinePoint,
    power: usize,
) -> AffinePoint {
    let mut out = point;
    for _ in 0..power {
        out = curve
            .apply_endomorphism(&endomorphism, out)
            .expect("validated endomorphism");
    }
    out
}

fn canonical_pair_entry(
    curve: &mut ShortWeierstrass,
    endomorphism: SpecialEndomorphism,
    mut entry: PairEntry,
    q: usize,
) -> PairEntry {
    let mut best_power = 0;
    let mut best_sign = 1_i64;
    let mut best_key = point_key(entry.output);
    for power in 0..q {
        let image = apply_power(curve, endomorphism, entry.output, power);
        for sign in [1_i64, -1_i64] {
            let candidate = if sign == 1 { image } else { curve.neg(image) };
            let key = point_key(candidate);
            if key < best_key {
                best_key = key;
                best_power = power;
                best_sign = sign;
            }
        }
    }
    entry.output = apply_power(curve, endomorphism, entry.output, best_power);
    entry.raw_terms = entry
        .raw_terms
        .into_iter()
        .map(|(point, coefficient)| {
            (
                apply_power(curve, endomorphism, point, best_power),
                coefficient * best_sign,
            )
        })
        .collect();
    if best_sign == -1 {
        entry.output = curve.neg(entry.output);
    }
    entry.raw_terms.sort_by_key(|term| point_key(term.0));
    entry
}

fn table_x_key(
    curve: &mut ShortWeierstrass,
    endomorphism: SpecialEndomorphism,
    point: AffinePoint,
    q: usize,
    folded: bool,
) -> Option<u64> {
    let mut x = point.coordinates()?.x;
    if !folded {
        return Some(x);
    }
    let mut key = x;
    for _ in 1..q {
        x = curve.apply_x_endomorphism(&endomorphism, x).ok()?;
        key = key.min(x);
    }
    Some(key)
}

fn point_key(point: AffinePoint) -> (u8, u64, u64) {
    match point {
        AffinePoint::Infinity => (0, 0, 0),
        AffinePoint::Affine(c) => (1, c.x, c.y),
    }
}

fn expected_pair_count(mechanism: Mechanism, n: usize, folded: bool) -> usize {
    if !folded {
        return n * n;
    }
    match mechanism {
        Mechanism::A => {
            assert_eq!(n % 3, 0);
            n * n / 3
        }
        Mechanism::B => {
            assert_eq!(n % 2, 0);
            n * n / 2
        }
    }
}

fn folded_orbit_count(mechanism: Mechanism, n: usize) -> usize {
    match mechanism {
        Mechanism::A => n / 3,
        Mechanism::B => n / 2,
    }
}

fn point_log_maps(
    curve: &mut ShortWeierstrass,
    mechanism: Mechanism,
    endomorphism: SpecialEndomorphism,
    eigenvalue: EndomorphismEigenvalue,
    modulus: u64,
    base: &FactorBase,
    folded: bool,
) -> Result<(BTreeMap<AffinePoint, (usize, u64)>, usize), String> {
    let mut map = BTreeMap::new();
    if !folded {
        for (index, &point) in base.points.iter().enumerate() {
            map.insert(point, (index, 1));
        }
        return Ok((map, base.len()));
    }
    let q = mechanism.orbit_size();
    let mut representatives = BTreeMap::<u64, usize>::new();
    for &point in &base.points {
        let mut orbit = Vec::new();
        for power in 0..q {
            orbit.push(apply_power(curve, endomorphism, point, power));
        }
        let rep_x = orbit
            .iter()
            .map(|p| p.coordinates().expect("affine").x)
            .min()
            .expect("nonempty");
        let column = match representatives.get(&rep_x) {
            Some(&column) => column,
            None => {
                let column = representatives.len();
                representatives.insert(rep_x, column);
                column
            }
        };
        let rep_point = base
            .points
            .iter()
            .find(|point| point.coordinates().expect("affine").x == rep_x)
            .copied()
            .expect("listed canonical representative");
        for power in 0..q {
            let image = apply_power(curve, endomorphism, rep_point, power);
            let negative = curve.neg(image);
            let lambda_power = mod_pow(eigenvalue.lambda, power as u64, modulus);
            map.insert(image, (column, lambda_power));
            map.insert(negative, (column, modulus - lambda_power));
        }
    }
    if representatives.len() != folded_orbit_count(mechanism, base.len()) {
        return Err("stabilised or non-closed base violates exact orbit count".into());
    }
    for &point in &base.points {
        if !map.contains_key(&point) {
            return Err("base point missing from folded point map".into());
        }
    }
    Ok((map, representatives.len()))
}

fn unknown_representatives(
    instance: &mut PublicInstance,
    base: &FactorBase,
) -> Result<Vec<CoordinateTarget>, String> {
    let (map, _) = point_log_maps(
        &mut instance.curve,
        instance.mechanism,
        instance.endomorphism,
        instance.eigenvalue,
        instance.n,
        base,
        true,
    )?;
    let mut representatives = Vec::new();
    for &point in &base.points {
        let &(column, multiplier) = map.get(&point).ok_or("base point not folded")?;
        if multiplier == 1 {
            representatives.push((column, point.coordinates().expect("affine")));
        }
    }
    representatives.sort_by_key(|representative| representative.0);
    let points = representatives
        .into_iter()
        .map(|representative| representative.1)
        .collect();
    Ok(points)
}

fn pair_table_memory_bytes(table: &PairTable) -> usize {
    let entries = std::mem::size_of_val(table.entries.as_slice());
    let rows: usize = table
        .entries
        .iter()
        .map(|entry| entry.row.capacity() * 8)
        .sum();
    let terms: usize = table
        .entries
        .iter()
        .map(|entry| entry.raw_terms.capacity() * std::mem::size_of::<(AffinePoint, i64)>())
        .sum();
    let x_index = table.by_x.len() * std::mem::size_of::<(u64, Vec<usize>)>()
        + table.by_x.values().map(Vec::len).sum::<usize>() * std::mem::size_of::<usize>();
    entries + rows + terms + x_index
}

fn canonical_pair_label(
    curve: &mut ShortWeierstrass,
    mechanism: Mechanism,
    endomorphism: SpecialEndomorphism,
    q: usize,
    base: &FactorBase,
    entry: &PairEntry,
) -> (Vec<usize>, Vec<(usize, i64)>, bool) {
    let point_indices: BTreeMap<_, _> = base
        .points
        .iter()
        .enumerate()
        .map(|(index, &point)| (point, index))
        .collect();
    let mut unsigned_orbit = BTreeSet::new();
    let mut signed_orbit = BTreeSet::new();
    for power in 0..q {
        let mut signed = Vec::new();
        let mut unsigned = Vec::new();
        for &(point, coefficient) in &entry.raw_terms {
            let image = apply_power(curve, endomorphism, point, power);
            let negative = curve.neg(image);
            let (index, sign) = if let Some(&index) = point_indices.get(&image) {
                (index, 1_i64)
            } else if let Some(&index) = point_indices.get(&negative) {
                (index, -1_i64)
            } else {
                panic!("pair label left its base")
            };
            signed.push((index, coefficient * sign));
            unsigned.push(index);
            if entry.raw_terms.len() == 1 {
                unsigned.push(index);
            }
        }
        unsigned.sort_unstable();
        signed.sort_by_key(|term| term.0);
        if signed.first().is_some_and(|term| term.1 < 0) {
            for term in &mut signed {
                term.1 = -term.1;
            }
        }
        // Entries are x-values, so overall sign is normalized for A and B.
        // Iota swaps the two antipodal signed sums instead of fixing either;
        // their free orbit retains one canonical one-unknown row.
        unsigned_orbit.insert(unsigned);
        signed_orbit.insert(signed);
    }
    let unsigned = unsigned_orbit.first().cloned().expect("nonempty orbit");
    let antipodal_class_pair = mechanism == Mechanism::B && unsigned_orbit.len() != q;
    let signed = signed_orbit.first().cloned().expect("nonempty orbit");
    (unsigned, signed, antipodal_class_pair)
}

fn build_pair_table(
    instance: &mut PublicInstance,
    base: &FactorBase,
    arm: Arm,
) -> Result<PairTable, String> {
    if arm.is_r0() {
        let n = base.len();
        let unknowns = 2 * n;
        let expected_entries = 2 * n * n;
        let mut point_map = BTreeMap::new();
        for (i, &pt) in base.points.iter().enumerate() {
            let neg_pt = instance.curve.neg(pt);
            point_map.insert(pt, i);
            point_map.insert(neg_pt, n + i);
        }
        let raw = r0_entries(&mut instance.curve, base);
        let mut entries = Vec::with_capacity(raw.len());
        let mut by_x = BTreeMap::<u64, Vec<usize>>::new();
        let mut by_point = BTreeMap::<CoordinateTarget, Vec<usize>>::new();
        for mut entry in raw {
            let mut row = vec![0_u64; unknowns];
            for &(pt, coeff) in &entry.raw_terms {
                let &col = point_map.get(&pt).ok_or("R0 term left base")?;
                let mag = coeff.unsigned_abs() % instance.n;
                let signed = if coeff < 0 {
                    sub_mod(0, mag, instance.n)
                } else {
                    mag
                };
                row[col] = add_mod(row[col], signed, instance.n);
            }
            entry.row = row;
            if let Some(coords) = entry.output.coordinates() {
                entry.x_key = Some(coords.x);
                let idx = entries.len();
                by_x.entry(coords.x).or_default().push(idx);
                by_point.entry(coords).or_default().push(idx);
            }
            entries.push(entry);
        }
        if entries.len() != expected_entries {
            return Err(format!(
                "R0 pair count mismatch: got {}, expected {expected_entries}",
                entries.len()
            ));
        }
        return Ok(PairTable {
            entries,
            by_x,
            by_point,
            unknowns,
            expected_entries,
            duplicates_removed: 0,
            fixed_entry_count: 0,
            one_unknown_pair: 0,
            one_unknown_doubling: 2 * n,
        });
    }
    let folded = arm.folded();
    let n = base.len();
    if folded && n % instance.mechanism.orbit_size() != 0 {
        return Err("folded base size is not divisible by orbit size".into());
    }
    let expected_entries = expected_pair_count(instance.mechanism, n, folded);
    let (point_map, unknowns) = point_log_maps(
        &mut instance.curve,
        instance.mechanism,
        instance.endomorphism,
        instance.eigenvalue,
        instance.n,
        base,
        folded,
    )?;
    let raw = nf_entries(&mut instance.curve, base);
    let fixed_entry_count = raw
        .iter()
        .filter(|entry| {
            entry
                .output
                .coordinates()
                .is_some_and(|coordinates| coordinates.x == 0)
        })
        .count();
    if folded && instance.mechanism == Mechanism::B && fixed_entry_count != 0 {
        return Err("B diagonal action has a fixed x=0 entry".into());
    }
    let mut unique = BTreeMap::new();
    let mut duplicates_removed = 0;
    let mut antipodal_orbits = BTreeSet::new();
    let mut antipodal_one_unknown_rows = 0_usize;
    let mut one_unknown_pair = 0_usize;
    let mut one_unknown_doubling = 0_usize;
    for (raw_index, entry) in raw.into_iter().enumerate() {
        let mut antipodal_class_pair = false;
        let key = if folded {
            let (unsigned, signed, antipodal) = canonical_pair_label(
                &mut instance.curve,
                instance.mechanism,
                instance.endomorphism,
                instance.mechanism.orbit_size(),
                base,
                &entry,
            );
            antipodal_class_pair = antipodal;
            (unsigned, signed, 0_usize)
        } else {
            (Vec::new(), Vec::new(), raw_index)
        };
        let mut entry = if folded {
            canonical_pair_entry(
                &mut instance.curve,
                instance.endomorphism,
                entry,
                instance.mechanism.orbit_size(),
            )
        } else {
            entry
        };
        entry.x_key = table_x_key(
            &mut instance.curve,
            instance.endomorphism,
            entry.output,
            instance.mechanism.orbit_size(),
            folded,
        );
        let mut row = vec![0_u64; unknowns];
        for &(point, coefficient) in &entry.raw_terms {
            let &(column, multiplier) = point_map
                .get(&point)
                .ok_or("canonical pair term left the shared base")?;
            let magnitude = mul_mod(multiplier, coefficient.unsigned_abs(), instance.n);
            let signed = if coefficient < 0 {
                sub_mod(0, magnitude, instance.n)
            } else {
                magnitude
            };
            row[column] = add_mod(row[column], signed, instance.n);
        }
        let row_support = row.iter().filter(|&&coefficient| coefficient != 0).count();
        let entry = PairEntry { row, ..entry };
        let is_doubling = entry.raw_terms.len() == 1;
        if unique.insert(key.clone(), entry).is_some() {
            duplicates_removed += 1;
        } else {
            if row_support == 1 {
                if is_doubling {
                    one_unknown_doubling += 1;
                } else {
                    one_unknown_pair += 1;
                }
            }
            if antipodal_class_pair {
                if row_support != 1 {
                    return Err("antipodal B entry is not a one-unknown row".into());
                }
                antipodal_orbits.insert(key.0);
                antipodal_one_unknown_rows += 1;
            }
        }
    }
    let entries: Vec<_> = unique.into_values().collect();
    if entries.len() != expected_entries {
        return Err(format!(
            "pair count mismatch: got {}, expected {expected_entries}",
            entries.len()
        ));
    }
    let (expected_pair_rows, expected_doubling_rows) = match (instance.mechanism, folded) {
        (_, false) => (0, n),
        (Mechanism::A, true) => (2 * n / 3, n / 3),
        (Mechanism::B, true) => (n / 2, n / 2),
    };
    if (one_unknown_pair, one_unknown_doubling) != (expected_pair_rows, expected_doubling_rows) {
        return Err("one-unknown entry certificate mismatch".into());
    }
    if folded && instance.mechanism == Mechanism::B {
        if antipodal_orbits.len() != n / 2 || antipodal_one_unknown_rows != n / 2 {
            return Err(format!(
                "B antipodal certificate mismatch: {} orbits and {} one-unknown rows",
                antipodal_orbits.len(),
                antipodal_one_unknown_rows
            ));
        }
    }
    let mut by_x = BTreeMap::<u64, Vec<usize>>::new();
    for (index, entry) in entries.iter().enumerate() {
        if let Some(key) = entry.x_key {
            by_x.entry(key).or_default().push(index);
        }
    }
    Ok(PairTable {
        entries,
        by_x,
        by_point: BTreeMap::new(),
        unknowns,
        expected_entries,
        duplicates_removed,
        fixed_entry_count,
        one_unknown_pair,
        one_unknown_doubling,
    })
}

impl PairTable {
    fn collision_pairs(&self) -> usize {
        self.by_x
            .values()
            .map(|bucket| bucket.len() * bucket.len().saturating_sub(1) / 2)
            .sum()
    }

    fn bucket_histogram(&self) -> BTreeMap<usize, usize> {
        let mut histogram = BTreeMap::new();
        for bucket in self.by_x.values() {
            *histogram.entry(bucket.len()).or_insert(0) += 1;
        }
        histogram
    }

    fn rank_table(&self, modulus: u64) -> Result<usize, String> {
        let rows: Vec<_> = self
            .entries
            .iter()
            .map(|entry| {
                let mut row = entry.row.clone();
                row.push(0);
                row
            })
            .collect();
        Ok(dense_rank_certificate(&rows, self.unknowns, modulus)?.rank)
    }
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
struct LaCounts {
    multiplications: u64,
    inversions: u64,
    additions: u64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct RankCertificate {
    columns: usize,
    modulus: u64,
    matrix: Vec<Vec<u64>>,
    rank: usize,
    pivots: Vec<usize>,
    solution: Option<Vec<u64>>,
    reverse_rank: usize,
    reverse_pivots: Vec<usize>,
    independent_solution_check: bool,
    counts: LaCounts,
    blake3_matrix_digest: String,
}

fn dense_rank_certificate(
    matrix: &[Vec<u64>],
    columns: usize,
    modulus: u64,
) -> Result<RankCertificate, String> {
    if !is_prime_u64(modulus)
        || matrix
            .iter()
            .any(|row| row.len() != columns + 1 || row.iter().any(|&x| x >= modulus))
    {
        return Err("malformed modular matrix".into());
    }
    let forward = eliminate(matrix, columns, modulus, false);
    let reverse = eliminate(matrix, columns, modulus, true);
    if forward.rank != reverse.rank {
        return Err("pivot-order rank disagreement".into());
    }
    let solution = if forward.rank == columns {
        let mut solution = vec![0; columns];
        for (row, &column) in forward.pivots.iter().enumerate() {
            solution[column] = forward.reduced[row][columns];
        }
        Some(solution)
    } else {
        None
    };
    if let Some(solution) = &solution {
        for row in matrix {
            let lhs = row[..columns]
                .iter()
                .zip(solution)
                .fold(0, |sum, (&a, &b)| {
                    add_mod(sum, mul_mod(a, b, modulus), modulus)
                });
            if lhs != row[columns] {
                return Err("rank solution does not satisfy an input row".into());
            }
        }
    }
    let digest = matrix_digest(matrix);
    Ok(RankCertificate {
        columns,
        modulus,
        matrix: matrix.to_vec(),
        rank: forward.rank,
        pivots: forward.pivots,
        solution,
        reverse_rank: reverse.rank,
        reverse_pivots: reverse.pivots,
        independent_solution_check: true,
        counts: forward.counts,
        blake3_matrix_digest: digest,
    })
}

struct Elimination {
    rank: usize,
    pivots: Vec<usize>,
    reduced: Vec<Vec<u64>>,
    counts: LaCounts,
}

fn eliminate(matrix: &[Vec<u64>], columns: usize, modulus: u64, reverse: bool) -> Elimination {
    let mut a = matrix.to_vec();
    let mut counts = LaCounts::default();
    let mut pivots = Vec::new();
    let order: Vec<usize> = if reverse {
        (0..columns).rev().collect()
    } else {
        (0..columns).collect()
    };
    for column in order {
        let Some(pivot) = (pivots.len()..a.len()).find(|&row| a[row][column] != 0) else {
            continue;
        };
        let rank = pivots.len();
        a.swap(rank, pivot);
        let inverse = mod_pow(a[rank][column], modulus - 2, modulus);
        counts.inversions += 1;
        for j in 0..=columns {
            a[rank][j] = mul_mod(a[rank][j], inverse, modulus);
            if a[rank][j] != 0 {
                counts.multiplications += 1;
            }
        }
        for row in 0..a.len() {
            if row == rank || a[row][column] == 0 {
                continue;
            }
            let factor = a[row][column];
            for j in 0..=columns {
                let product = mul_mod(factor, a[rank][j], modulus);
                counts.multiplications += 1;
                a[row][j] = sub_mod(a[row][j], product, modulus);
                counts.additions += 1;
            }
        }
        pivots.push(column);
        if pivots.len() == columns {
            break;
        }
    }
    Elimination {
        rank: pivots.len(),
        pivots,
        reduced: a,
        counts,
    }
}

fn verify_rank_certificate(certificate: &RankCertificate) -> Result<(), String> {
    let recomputed = dense_rank_certificate(
        &certificate.matrix,
        certificate.columns,
        certificate.modulus,
    )?;
    if recomputed.rank != certificate.rank
        || recomputed.reverse_rank != certificate.reverse_rank
        || recomputed.pivots != certificate.pivots
        || recomputed.reverse_pivots != certificate.reverse_pivots
        || recomputed.solution != certificate.solution
        || recomputed.blake3_matrix_digest != certificate.blake3_matrix_digest
    {
        return Err("rank certificate replay mismatch".into());
    }
    Ok(())
}

fn matrix_digest(matrix: &[Vec<u64>]) -> String {
    let mut bytes = Vec::new();
    for row in matrix {
        for &value in row {
            bytes.extend_from_slice(&value.to_le_bytes());
        }
    }
    blake3::hash(&bytes).to_hex().to_string()
}

#[derive(Clone, Debug)]
struct RelationHit {
    matrix_row: Vec<u64>,
    geometric: LinearRelation,
    semaev_zero: bool,
    entry_index: usize,
    probe: usize,
    power: usize,
    sign: i64,
    current: AffinePoint,
}

#[derive(Clone, Debug)]
struct TableHits {
    rows: Vec<RelationHit>,
    hit_comparisons: u64,
}

fn reached_entries(buckets: &[Vec<usize>]) -> BTreeSet<usize> {
    buckets
        .iter()
        .flat_map(|bucket| bucket.iter().copied())
        .collect()
}

fn table_hits(
    instance: &mut PublicInstance,
    table: &PairTable,
    arm: Arm,
    current: AffinePoint,
    target: AffinePoint,
    alpha: u64,
    beta: u64,
) -> Result<TableHits, String> {
    if arm.is_r0() {
        let Some(coords) = current.coordinates() else {
            return Ok(TableHits {
                rows: Vec::new(),
                hit_comparisons: 0,
            });
        };
        let Some(bucket) = table.by_point.get(&coords) else {
            return Ok(TableHits {
                rows: Vec::new(),
                hit_comparisons: 0,
            });
        };
        let mut rows = Vec::with_capacity(bucket.len());
        for &entry_index in bucket {
            let entry = &table.entries[entry_index];
            let terms: Vec<_> = entry
                .raw_terms
                .iter()
                .map(|&(pt, coeff)| RelationTerm {
                    point: pt.coordinates().expect("affine"),
                    coefficient: coeff,
                })
                .collect();
            let geometric = LinearRelation {
                generator: instance.generator,
                target: target.coordinates().unwrap_or(instance.generator),
                alpha,
                beta,
                terms,
            };
            let output_x = coords.x;
            let first_x = entry.raw_terms[0].0.coordinates().expect("affine").x;
            let second_x = if entry.raw_terms.len() == 1 {
                first_x
            } else {
                entry.raw_terms[1].0.coordinates().expect("affine").x
            };
            let semaev_zero = instance
                .curve
                .semaev_s3([first_x, second_x, output_x])
                .value
                == 0;
            rows.push(RelationHit {
                matrix_row: entry.row.clone(),
                geometric,
                semaev_zero,
                entry_index,
                probe: 0,
                power: 0,
                sign: 1,
                current,
            });
        }
        return Ok(TableHits {
            hit_comparisons: rows.len() as u64,
            rows,
        });
    }
    let q = if arm.folded() {
        instance.mechanism.orbit_size()
    } else {
        1
    };
    let lambda_inverse = mod_pow(instance.eigenvalue.lambda, instance.n - 2, instance.n);
    let probed_points: Vec<_> = (0..q)
        .map(|probe| apply_power(&mut instance.curve, instance.endomorphism, current, probe))
        .collect();
    let buckets: Vec<Vec<usize>> = probed_points
        .iter()
        .filter_map(|point| point.coordinates())
        .filter_map(|coordinates| table.by_x.get(&coordinates.x).cloned())
        .collect();
    // All q probes are counted by the caller.  Reached entries are deduplicated
    // per walk state, including a fixed C entry reached by all three probes.
    let reached = reached_entries(&buckets);
    let mut rows = Vec::with_capacity(reached.len());
    let mut hit_comparisons = 0_u64;
    for entry_index in reached {
        let entry = &table.entries[entry_index];
        let mut matched = false;
        'entry: for (probe, probed) in probed_points.iter().enumerate() {
            for power in 0..q {
                let image = apply_power(&mut instance.curve, instance.endomorphism, *probed, power);
                for sign in [1_i64, -1_i64] {
                    let signed = if sign == 1 {
                        image
                    } else {
                        instance.curve.neg(image)
                    };
                    hit_comparisons += 1;
                    if signed != entry.output {
                        continue;
                    }
                    let total = (probe + power) % q;
                    let inverse_power = (q - total) % q;
                    let scale = if sign == 1 {
                        mod_pow(lambda_inverse, total as u64, instance.n)
                    } else {
                        instance.n - mod_pow(lambda_inverse, total as u64, instance.n)
                    };
                    let matrix_row = entry
                        .row
                        .iter()
                        .map(|&value| mul_mod(value, scale, instance.n))
                        .collect();
                    let inverse_negates =
                        matches!(instance.endomorphism, SpecialEndomorphism::J1728 { .. })
                            && total == 1;
                    let relation_sign = if inverse_negates { -sign } else { sign };
                    let mut terms = Vec::new();
                    for &(point, coefficient) in &entry.raw_terms {
                        let transformed = apply_power(
                            &mut instance.curve,
                            instance.endomorphism,
                            point,
                            inverse_power,
                        );
                        terms.push(RelationTerm {
                            point: transformed
                                .coordinates()
                                .ok_or("infinite pair term cannot verify")?,
                            coefficient: coefficient
                                .checked_mul(relation_sign)
                                .ok_or("relation coefficient overflow")?,
                        });
                    }
                    let geometric = LinearRelation {
                        generator: instance.generator,
                        target: target.coordinates().unwrap_or(instance.generator),
                        alpha,
                        beta,
                        terms,
                    };
                    let output_x = entry
                        .output
                        .coordinates()
                        .ok_or("cannot evaluate Semaev at infinity")?
                        .x;
                    let first_x = entry.raw_terms[0]
                        .0
                        .coordinates()
                        .ok_or("infinite pair term")?
                        .x;
                    let second_x = if entry.raw_terms.len() == 1 {
                        first_x
                    } else {
                        entry.raw_terms[1]
                            .0
                            .coordinates()
                            .ok_or("infinite pair term")?
                            .x
                    };
                    let semaev_zero = instance
                        .curve
                        .semaev_s3([first_x, second_x, output_x])
                        .value
                        == 0;
                    rows.push(RelationHit {
                        matrix_row,
                        geometric,
                        semaev_zero,
                        entry_index,
                        probe,
                        power,
                        sign,
                        current,
                    });
                    matched = true;
                    break 'entry;
                }
            }
        }
        if !matched {
            return Err("reached entry failed point-level sign resolution".into());
        }
    }
    Ok(TableHits {
        rows,
        hit_comparisons,
    })
}

#[derive(Clone)]
struct WalkTransitions {
    scalars: [u64; WALK_BRANCHES],
    points: [AffinePoint; WALK_BRANCHES],
}

fn build_walk_transitions(
    instance: &mut PublicInstance,
    stream: &mut FrozenStream,
) -> Result<WalkTransitions, String> {
    let generator = AffinePoint::Affine(instance.generator);
    let mut scalars = [0_u64; WALK_BRANCHES];
    let mut points = [AffinePoint::Infinity; WALK_BRANCHES];
    for (scalar, point) in scalars.iter_mut().zip(points.iter_mut()) {
        *scalar = stream.below(instance.n).ok_or("zero subgroup order")?;
        *point = instance.curve.scalar_mul(generator, *scalar);
    }
    Ok(WalkTransitions { scalars, points })
}

fn walk_to_table(
    instance: &mut PublicInstance,
    table: &PairTable,
    arm: Arm,
    target: AffinePoint,
    beta: u64,
    transitions: &WalkTransitions,
    stream: &mut FrozenStream,
    max_steps: usize,
) -> Result<(Vec<RelationHit>, Value), String> {
    let g = AffinePoint::Affine(instance.generator);
    let mut steps = 0_usize;
    let mut restarts = 0_u64;
    let mut probes = 0_u64;
    let mut cycle_steps = 0_u64;
    let mut cycle_detected = 0_u64;
    let mut cycle_checks = 0_u64;
    let mut hit_comparisons = 0_u64;
    while steps < max_steps {
        let mut alpha = stream.below(instance.n).ok_or("zero subgroup order")?;
        let alpha_g = instance.curve.scalar_mul(g, alpha);
        let beta_target = if beta == 0 {
            AffinePoint::Infinity
        } else {
            instance.curve.scalar_mul(target, beta)
        };
        let mut current = instance.curve.add(alpha_g, beta_target);
        let mut saved = current;
        let mut saved_step = 0_usize;
        let mut walk_steps = 0_usize;
        let mut next_save = 1_usize;
        for _ in 0..RESTART_STEPS {
            if steps == max_steps {
                break;
            }
            steps += 1;
            walk_steps += 1;
            probes += if arm.folded() {
                instance.mechanism.orbit_size() as u64
            } else {
                1
            };
            let mut hits = table_hits(instance, table, arm, current, target, alpha, beta)?;
            hit_comparisons += hits.hit_comparisons;
            if !hits.rows.is_empty() {
                for hit in &mut hits.rows {
                    hit.geometric.target = target.coordinates().unwrap_or(instance.generator);
                }
                let rows_emitted = hits.rows.len();
                return Ok((
                    hits.rows,
                    json!({
                        "walks": 1,
                        "steps": steps,
                        "steps_to_hit": steps - 1,
                        "restarts": restarts,
                        "probes": probes,
                        "cycle_steps": cycle_steps,
                        "cycle_detected": cycle_detected,
                        "cycle_checks": cycle_checks,
                        "hit_comparisons": hit_comparisons,
                        "hits": 1,
                        "rows_emitted": rows_emitted,
                        "cap_steps_per_walk": RESTART_STEPS,
                    }),
                ));
            }
            let Some(c) = current.coordinates() else {
                break;
            };
            let index = c.x as usize % WALK_BRANCHES;
            current = instance.curve.add(current, transitions.points[index]);
            alpha = add_mod(alpha, transitions.scalars[index], instance.n);
            cycle_checks += 1;
            if current == saved {
                let length = walk_steps - saved_step;
                cycle_steps += length as u64;
                cycle_detected += 1;
                break;
            }
            if walk_steps == next_save {
                saved = current;
                saved_step = walk_steps;
                next_save = next_save.saturating_mul(2);
            }
        }
        restarts += 1;
    }
    Ok((
        Vec::new(),
        json!({
            "walks": 1,
            "steps": steps,
            "restarts": restarts,
            "probes": probes,
            "cycle_steps": cycle_steps,
            "cycle_detected": cycle_detected,
            "cycle_checks": cycle_checks,
            "hit_comparisons": hit_comparisons,
            "hits": 0,
            "rows_emitted": 0,
            "cap_steps_per_walk": RESTART_STEPS,
        }),
    ))
}

fn aggregate_walk_receipts(receipts: &[Value]) -> Value {
    let keys = [
        "walks",
        "restarts",
        "steps",
        "cycle_steps",
        "cycle_detected",
        "cycle_checks",
        "probes",
        "hit_comparisons",
        "hits",
        "rows_emitted",
    ];
    let mut totals = serde_json::Map::new();
    for key in keys {
        let total = receipts
            .iter()
            .map(|receipt| receipt[key].as_u64().unwrap_or(0))
            .sum::<u64>();
        totals.insert(key.into(), total.into());
    }
    Value::Object(totals)
}

#[derive(Clone, Debug)]
struct Holdout {
    kind: String,
    target: CoordinateTarget,
    commitment: Option<String>,
}

fn natural_holdouts(
    instance: &mut PublicInstance,
    count: usize,
    base_excluded: &BTreeSet<u64>,
    stream: &mut FrozenStream,
) -> Result<(Vec<Holdout>, Vec<Value>, bool), String> {
    let mut available = BTreeSet::new();
    for x in 1..instance.curve.field.p {
        if let Some(point) = instance.curve.lift_x(x) {
            if instance.curve.scalar_mul(point, instance.n) == AffinePoint::Infinity {
                let target = instance.curve.scalar_mul(point, instance.h);
                if let Some(coordinates) = target.coordinates() {
                    if !base_excluded.contains(&coordinates.x)
                        && coordinates.x != instance.generator.x
                    {
                        available.insert(coordinates.x);
                    }
                }
            }
        }
    }
    if available.len() < 64 {
        return Ok((Vec::new(), Vec::new(), false));
    }
    let mut out = Vec::new();
    let mut accepted_x = BTreeSet::new();
    let mut rejections = Vec::new();
    let mut attempts = 0_usize;
    while out.len() < count {
        attempts += 1;
        if attempts > 10_000 {
            return Err("holdout rejection cap".into());
        }
        let x = stream
            .below(instance.curve.field.p)
            .ok_or("zero field modulus")?;
        let Some(point) = instance.curve.lift_x(x) else {
            rejections.push(json!({"x": x, "reason": "nonsquare"}));
            continue;
        };
        let target = instance.curve.scalar_mul(point, instance.h);
        let Some(target) = target.coordinates() else {
            rejections.push(json!({"x": x, "reason": "cofactor_O"}));
            continue;
        };
        let reason = if target.x == instance.generator.x {
            Some("is_generator")
        } else if accepted_x.contains(&target.x) {
            Some("duplicate")
        } else if base_excluded.contains(&target.x) {
            Some("in_base")
        } else {
            None
        };
        if let Some(reason) = reason {
            rejections.push(json!({"x": x, "target_x": target.x, "reason": reason}));
            continue;
        }
        accepted_x.insert(target.x);
        out.push(Holdout {
            kind: "natural".into(),
            target,
            commitment: None,
        });
    }
    Ok((out, rejections, true))
}

#[derive(Clone, Debug, Default)]
struct CounterDelta {
    field: FieldOpCounts,
    group: GroupOpCounts,
}

fn snapshot(instance: &PublicInstance) -> (FieldOpCounts, GroupOpCounts) {
    (instance.curve.field.counts, instance.curve.group_counts)
}

fn delta_since(instance: &PublicInstance, start: (FieldOpCounts, GroupOpCounts)) -> CounterDelta {
    let field = |a: u64, b: u64| a.saturating_sub(b);
    CounterDelta {
        field: FieldOpCounts {
            multiplications: field(
                instance.curve.field.counts.multiplications,
                start.0.multiplications,
            ),
            squarings: field(instance.curve.field.counts.squarings, start.0.squarings),
            inversions: field(instance.curve.field.counts.inversions, start.0.inversions),
            additions: field(instance.curve.field.counts.additions, start.0.additions),
            subtractions: field(
                instance.curve.field.counts.subtractions,
                start.0.subtractions,
            ),
            negations: field(instance.curve.field.counts.negations, start.0.negations),
            square_roots: field(
                instance.curve.field.counts.square_roots,
                start.0.square_roots,
            ),
            legendre_tests: field(
                instance.curve.field.counts.legendre_tests,
                start.0.legendre_tests,
            ),
            sqrt_multiplications: field(
                instance.curve.field.counts.sqrt_multiplications,
                start.0.sqrt_multiplications,
            ),
            sqrt_squarings: field(
                instance.curve.field.counts.sqrt_squarings,
                start.0.sqrt_squarings,
            ),
        },
        group: GroupOpCounts {
            additions: field(instance.curve.group_counts.additions, start.1.additions),
            doublings: field(instance.curve.group_counts.doublings, start.1.doublings),
            negations: field(instance.curve.group_counts.negations, start.1.negations),
            scalar_multiplications: field(
                instance.curve.group_counts.scalar_multiplications,
                start.1.scalar_multiplications,
            ),
            endomorphism_evaluations: field(
                instance.curve.group_counts.endomorphism_evaluations,
                start.1.endomorphism_evaluations,
            ),
        },
    }
}

fn counter_json(delta: CounterDelta, probes: u64) -> Value {
    let base = 10 * delta.field.multiplications + 8 * delta.field.squarings + delta.field.linear();
    let c_r_x10 = if delta.field.square_roots > 0 {
        (10 * delta.field.sqrt_multiplications + 8 * delta.field.sqrt_squarings)
            / delta.field.square_roots
    } else {
        0
    };
    json!({
        "M": delta.field.multiplications,
        "S": delta.field.squarings,
        "I": delta.field.inversions,
        "A": delta.field.linear(),
        "additions": delta.field.additions,
        "subtractions": delta.field.subtractions,
        "negations": delta.field.negations,
        "square_roots": delta.field.square_roots,
        "legendre_tests": delta.field.legendre_tests,
        "sqrt_M": delta.field.sqrt_multiplications,
        "sqrt_S": delta.field.sqrt_squarings,
        "c_R_x10": c_r_x10,
        "group": {
            "additions": delta.group.additions,
            "doublings": delta.group.doublings,
            "negations": delta.group.negations,
            "scalar_multiplications": delta.group.scalar_multiplications,
            "endomorphism_evaluations": delta.group.endomorphism_evaluations,
        },
        "probes": probes,
        "W40_x10": base + 400 * delta.field.inversions + 20 * probes,
        "W60_x10": base + 600 * delta.field.inversions + 20 * probes,
        "W100_x10": base + 1000 * delta.field.inversions + 20 * probes,
        "sqrt_weight": "none; roots and Legendre tests charged in place"
    })
}

#[derive(Clone, Debug)]
struct ArmResult {
    arm: Arm,
    base: FactorBase,
    certificate: RankCertificate,
    common_logs: BTreeMap<u64, u64>,
    holdout_scalars: BTreeMap<CoordinateTarget, u64>,
}

fn run_arm(
    instance: &mut PublicInstance,
    base: FactorBase,
    arm: Arm,
    base_audit: Value,
    holdouts: &[Holdout],
    replicate: usize,
    max_steps: usize,
    log: &mut ReplayLog,
) -> Result<ArmResult, String> {
    let setup_start = snapshot(instance);
    let table = build_pair_table(instance, &base, arm)?;
    let representatives = if arm.folded() {
        unknown_representatives(instance, &base)?
    } else {
        Vec::new()
    };
    let representative_json: Vec<_> = representatives
        .iter()
        .enumerate()
        .map(|(orbit, &rep)| json!({"orbit": orbit, "x": rep.x, "y": rep.y}))
        .collect();
    let inst_digest = hex::encode(instance_digest(instance));
    let base_digest = hex::encode(base_digest(instance, arm, &base));
    log.emit(json!({
        "record": "base_certificate",
        "arm": arm.name(),
        "construction": base_audit,
        "accepted": base.len(),
        "x_classes": base.len(),
        "G_membership_checks": base.len(),
        "base_digest": base_digest,
        "base": base.points.iter().map(|&point| point_json(point)).collect::<Vec<_>>(),
    }));
    log.emit(json!({
        "record": "pair_table_certificate",
        "mechanism": instance.mechanism,
        "arm": arm.name(),
        "inst_digest": inst_digest,
        "base_digest": base_digest,
        "unknown_representatives": representative_json,
        "base_x_classes": base.len(),
        "unknowns": table.unknowns,
        "entries": table.entries.len(),
        "expected_entries": table.expected_entries,
        "duplicates_removed": table.duplicates_removed,
        "fixed_entry_count": table.fixed_entry_count,
        "one_unknown_entries": {"pair": table.one_unknown_pair, "doubling": table.one_unknown_doubling},
        "orbit_size": if arm.folded() { instance.mechanism.orbit_size() } else { 1 },
        "distinct_keys": table.by_x.len(),
        "bucket_histogram": table.bucket_histogram(),
        "collision_pairs": table.collision_pairs(),
        "collision_occupancy": instance.n,
        "collisions_dropped": 0,
        "rank_table": table.rank_table(instance.n)?,
        "memory_bytes": pair_table_memory_bytes(&table),
        "memory_accounting": "allocated table payload/index; peak RSS not measured",
        "exact_count_ok": table.entries.len() == table.expected_entries,
        "S0": counter_json(delta_since(instance, setup_start), 0),
    }));

    let relation_start = snapshot(instance);
    let mut stream = public_stream(format!(
        "{}/{}/0/walk/{replicate}",
        instance.mechanism.context_name(),
        arm.name()
    ));
    let transition_start = snapshot(instance);
    let transitions = build_walk_transitions(instance, &mut stream)?;
    let transition_counters = counter_json(delta_since(instance, transition_start), 0);
    let mut matrix = Vec::<Vec<u64>>::new();
    let mut row_hashes = BTreeSet::new();
    let mut duplicates = 0_u64;
    let mut relation_receipts = Vec::new();
    let mut verification_receipts = Vec::new();
    let mut row_ids = BTreeSet::new();
    let mut witness_hashes = BTreeSet::new();
    let mut normalized_coefficients = BTreeMap::<Vec<u64>, u64>::new();
    let mut trivial_rows = 0_u64;
    let inconsistent_rows = 0_u64;
    let mut rows_emitted = 0_u64;
    let mut distinct_keys_hit = BTreeSet::new();
    let mut transport_new_rows = 0_u64;
    let mut incremental_la = LaCounts::default();
    let relation_cap = table.unknowns.saturating_mul(6).saturating_add(32);
    if arm.is_r0() {
        let n_base = base.len();
        for i in 0..n_base {
            let mut id_row = vec![0_u64; table.unknowns + 1];
            id_row[i] = 1;
            id_row[n_base + i] = 1;
            let row_id = row_id_v13(instance, arm, &base, &id_row);
            row_ids.insert(row_id);
            row_hashes.insert(hex::encode(row_id));
            normalized_coefficients.insert(id_row[..table.unknowns].to_vec(), 0);
            matrix.push(id_row);
        }
    }
    for walk_index in 0..relation_cap {
        let (hits, receipt) = walk_to_table(
            instance,
            &table,
            arm,
            AffinePoint::Affine(instance.generator),
            0,
            &transitions,
            &mut stream,
            max_steps,
        )?;
        rows_emitted += hits.len() as u64;
        for hit in &hits {
            if let Some(key) = table.entries[hit.entry_index].x_key {
                distinct_keys_hit.insert(key);
            }
        }
        relation_receipts.push(receipt);
        for hit in hits {
            let verification_start = snapshot(instance);
            let verified = instance.curve.verify_linear_relation(&hit.geometric);
            verification_receipts.push(json!({
                "sum_check": verified,
                "semaev_zero": hit.semaev_zero,
                "counters": counter_json(delta_since(instance, verification_start), 0),
            }));
            instance.curve.field.counts = verification_start.0;
            instance.curve.group_counts = verification_start.1;
            if !verified || !hit.semaev_zero {
                return Err("independent point/Semaev verification rejected a relation".into());
            }
            let mut row = hit.matrix_row.clone();
            row.push(hit.geometric.alpha);
            let transport = match (arm, instance.mechanism) {
                (Arm::T, Mechanism::A) => Some(sub_mod(1, instance.eigenvalue.lambda, instance.n)),
                (Arm::T, Mechanism::B) => Some(add_mod(1, instance.eigenvalue.lambda, instance.n)),
                _ => None,
            };
            let mut candidate_rows = vec![(row, false)];
            if let Some(multiplier) = transport {
                let transported = candidate_rows[0]
                    .0
                    .iter()
                    .map(|&value| mul_mod(value, multiplier, instance.n))
                    .collect();
                candidate_rows.push((transported, true));
            }
            for (candidate, is_transport) in candidate_rows {
                let normalized = match normalize_row(&candidate, instance.n) {
                    Ok(Some(row)) => row,
                    Ok(None) => {
                        trivial_rows += 1;
                        continue;
                    }
                    Err(_) => {
                        return Err("inconsistent emitted row".into());
                    }
                };
                let columns = normalized.len() - 1;
                if let Some(&previous_rhs) = normalized_coefficients.get(&normalized[..columns]) {
                    if previous_rhs != normalized[columns] {
                        return Err("equal normalized coefficients with inconsistent RHS".into());
                    }
                } else {
                    normalized_coefficients
                        .insert(normalized[..columns].to_vec(), normalized[columns]);
                }
                let row_id = row_id_v13(instance, arm, &base, &normalized);
                witness_hashes.insert(hex::encode(witness_hash_v13(
                    &row_id,
                    &hit,
                    walk_index as u64,
                    relation_receipts
                        .last()
                        .and_then(|receipt| receipt["steps"].as_u64())
                        .unwrap_or(0),
                )));
                if !row_ids.insert(row_id) {
                    duplicates += 1;
                    continue;
                }
                if is_transport {
                    transport_new_rows += 1;
                }
                row_hashes.insert(hex::encode(row_id));
                matrix.push(normalized);
            }
        }
        if matrix.len() >= table.unknowns {
            let certificate = dense_rank_certificate(&matrix, table.unknowns, instance.n)?;
            if certificate.rank < table.unknowns {
                incremental_la.multiplications += certificate.counts.multiplications;
                incremental_la.inversions += certificate.counts.inversions;
                incremental_la.additions += certificate.counts.additions;
            }
            if certificate.rank == table.unknowns {
                let logs = certificate.solution.clone().expect("full-rank solution");
                let transport_rank_increment = if arm == Arm::T {
                    if transport_new_rows != 0 {
                        return Err("transport produced a non-unit new row".into());
                    }
                    Some(0)
                } else {
                    None
                };
                let log_verification = verify_base_logs(instance, &base, arm, &logs)?;
                if log_verification["all_logs_verified"] != true {
                    return Err("independent base-log verification failed".into());
                }
                let common_logs = quotient_logs(instance, &base, arm, &logs)?;
                let walk_totals = aggregate_walk_receipts(&relation_receipts);
                let probes = walk_totals["probes"].as_u64().unwrap_or(0);
                let rank_table = table.rank_table(instance.n)?;
                if rank_table != table.unknowns || certificate.rank != rank_table {
                    return Err("rank/rank_reachable/rank_table invariant failed".into());
                }
                log.emit(json!({
                    "record": "rank_certificate",
                    "mechanism": instance.mechanism,
                    "arm": arm.name(),
                    "certificate": certificate,
                    "S2": {
                        "M": certificate.counts.multiplications + incremental_la.multiplications,
                        "S": 0,
                        "I": certificate.counts.inversions + incremental_la.inversions,
                        "A": certificate.counts.additions + incremental_la.additions,
                        "square_roots": 0,
                        "S2.final": {
                            "M": certificate.counts.multiplications,
                            "I": certificate.counts.inversions,
                            "A": certificate.counts.additions,
                        },
                        "S2.incremental": {
                            "M": incremental_la.multiplications,
                            "I": incremental_la.inversions,
                            "A": incremental_la.additions,
                        },
                        "W40_x10": 10 * (certificate.counts.multiplications + incremental_la.multiplications)
                            + 400 * (certificate.counts.inversions + incremental_la.inversions)
                            + (certificate.counts.additions + incremental_la.additions),
                        "W60_x10": 10 * (certificate.counts.multiplications + incremental_la.multiplications)
                            + 600 * (certificate.counts.inversions + incremental_la.inversions)
                            + (certificate.counts.additions + incremental_la.additions),
                        "W100_x10": 10 * (certificate.counts.multiplications + incremental_la.multiplications)
                            + 1000 * (certificate.counts.inversions + incremental_la.inversions)
                            + (certificate.counts.additions + incremental_la.additions),
                        "pivot_order_replayed_in_reverse": true,
                    },
                    "base_log_verification": log_verification,
                    "transport_rank_increment": transport_rank_increment,
                    "transport_new_rows": transport_new_rows,
                    "duplicate_rows": duplicates,
                    "inconsistent_rows": inconsistent_rows,
                    "trivial_rows": trivial_rows,
                    "distinct_rows": matrix.len(),
                    "rows_emitted": rows_emitted,
                    "relation_hashes": row_hashes,
                    "row_ids": row_ids.iter().map(|id| hex::encode(id)).collect::<Vec<_>>(),
                    "witness_hashes": witness_hashes,
                    "rank": certificate.rank,
                    "rank_reachable": certificate.rank,
                    "rank_table": rank_table,
                    "rank_collision_rows": rank_table - certificate.rank,
                    "distinct_keys": table.by_x.len(),
                    "distinct_keys_hit": distinct_keys_hit.len(),
                    "bucket_histogram": table.bucket_histogram(),
                    "collision_pairs": table.collision_pairs(),
                    "collisions_dropped": 0,
                    "cap": relation_cap,
                    "stop_reason": "rank_complete",
                    "S1": counter_json(delta_since(instance, relation_start), probes),
                    "S1.setup": transition_counters,
                    "walks": walk_totals["walks"],
                    "restarts": walk_totals["restarts"],
                    "steps": walk_totals["steps"],
                    "cycle_steps": walk_totals["cycle_steps"],
                    "probes": probes,
                    "hits": walk_totals["hits"],
                    "walk_records": relation_receipts,
                    "relation_verification": verification_receipts,
                    "stream": stream.receipt(),
                }));
                let holdout_scalars = if holdouts.is_empty() {
                    BTreeMap::new()
                } else {
                    descend_holdouts(
                        instance,
                        &table,
                        arm,
                        &logs,
                        holdouts,
                        &transitions,
                        replicate,
                        max_steps,
                        log,
                    )?
                };
                return Ok(ArmResult {
                    arm,
                    base,
                    certificate,
                    common_logs,
                    holdout_scalars,
                });
            }
        }
    }
    let reachable = dense_rank_certificate(&matrix, table.unknowns, instance.n)?.rank;
    let saturated_without_rank =
        distinct_keys_hit.len() == table.by_x.len() && reachable != table.unknowns;
    let walk_totals = aggregate_walk_receipts(&relation_receipts);
    let probes = walk_totals["probes"].as_u64().unwrap_or(0);
    let stop_reason = if saturated_without_rank {
        "solver_failure"
    } else {
        "cap_reached"
    };
    log.emit(json!({
        "record": "blocked",
        "arm": arm.name(),
        "reason": stop_reason,
        "stop_reason": stop_reason,
        "rows_emitted": rows_emitted,
        "distinct_rows": matrix.len(),
        "duplicate_rows": duplicates,
        "inconsistent_rows": inconsistent_rows,
        "trivial_rows": trivial_rows,
        "unknowns": table.unknowns,
        "rank": reachable,
        "rank_reachable": reachable,
        "rank_table": table.rank_table(instance.n)?,
        "distinct_keys": table.by_x.len(),
        "distinct_keys_hit": distinct_keys_hit.len(),
        "cap": relation_cap,
        "walks": walk_totals["walks"],
        "restarts": walk_totals["restarts"],
        "steps": walk_totals["steps"],
        "cycle_steps": walk_totals["cycle_steps"],
        "probes": probes,
        "hits": walk_totals["hits"],
        "S1": counter_json(delta_since(instance, relation_start), probes),
        "S1.setup": transition_counters,
        "stream": stream.receipt(),
    }));
    Err(format!("{} stopped with {stop_reason}", arm.name()))
}

fn verify_base_logs(
    instance: &mut PublicInstance,
    base: &FactorBase,
    arm: Arm,
    logs: &[u64],
) -> Result<Value, String> {
    let start = snapshot(instance);
    if arm.is_r0() {
        let n = base.len();
        let mut verified = logs.len() == 2 * n;
        for (i, &point) in base.points.iter().enumerate() {
            let neg_point = instance.curve.neg(point);
            verified &= instance
                .curve
                .scalar_mul(AffinePoint::Affine(instance.generator), logs[i])
                == point;
            verified &= instance
                .curve
                .scalar_mul(AffinePoint::Affine(instance.generator), logs[n + i])
                == neg_point;
        }
        let verification = counter_json(delta_since(instance, start), 0);
        instance.curve.field.counts = start.0;
        instance.curve.group_counts = start.1;
        return Ok(json!({"all_logs_verified": verified, "verification": verification}));
    }
    let (point_map, _) = point_log_maps(
        &mut instance.curve,
        instance.mechanism,
        instance.endomorphism,
        instance.eigenvalue,
        instance.n,
        base,
        arm.folded(),
    )?;
    let mut verified = true;
    for &point in &base.points {
        let &(column, multiplier) = point_map.get(&point).ok_or("base log map missing point")?;
        let scalar = mul_mod(logs[column], multiplier, instance.n);
        let left = instance
            .curve
            .scalar_mul(AffinePoint::Affine(instance.generator), scalar);
        let right = point;
        verified &= left == right;
    }
    let verification = counter_json(delta_since(instance, start), 0);
    instance.curve.field.counts = start.0;
    instance.curve.group_counts = start.1;
    Ok(json!({"all_logs_verified": verified, "verification": verification}))
}

fn quotient_logs(
    instance: &PublicInstance,
    base: &FactorBase,
    arm: Arm,
    logs: &[u64],
) -> Result<BTreeMap<u64, u64>, String> {
    let mut out = BTreeMap::new();
    if arm.is_r0() {
        for (&point, &log) in base.points.iter().zip(logs.iter().take(base.len())) {
            out.insert(point.coordinates().expect("affine").x, log);
        }
        return Ok(out);
    }
    if arm.folded() {
        let mut curve = instance.curve.clone();
        let (map, _) = point_log_maps(
            &mut curve,
            instance.mechanism,
            instance.endomorphism,
            instance.eigenvalue,
            instance.n,
            base,
            true,
        )?;
        for &point in &base.points {
            let x = point.coordinates().expect("affine").x;
            let &(column, multiplier) = map.get(&point).expect("mapped base");
            let log = mul_mod(logs[column], multiplier, instance.n);
            if let Some(previous) = out.insert(x, log) {
                if previous != log {
                    return Err("inconsistent quotient log".into());
                }
            }
        }
    } else {
        for (&point, &log) in base.points.iter().zip(logs) {
            out.insert(point.coordinates().expect("affine").x, log);
        }
    }
    Ok(out)
}

fn descend_holdouts(
    instance: &mut PublicInstance,
    table: &PairTable,
    arm: Arm,
    logs: &[u64],
    holdouts: &[Holdout],
    transitions: &WalkTransitions,
    replicate: usize,
    max_steps: usize,
    log: &mut ReplayLog,
) -> Result<BTreeMap<CoordinateTarget, u64>, String> {
    let start = snapshot(instance);
    let mut stream = public_stream(format!(
        "{}/{}/0/descent/{replicate}",
        instance.mechanism.context_name(),
        arm.name()
    ));
    let mut solved = BTreeMap::new();
    let mut checks = Vec::new();
    let mut verification_receipts = Vec::new();
    let mut walk_receipts = Vec::new();
    for holdout in holdouts {
        let target = AffinePoint::Affine(holdout.target);
        let (hits, receipt) = walk_to_table(
            instance,
            table,
            arm,
            target,
            1,
            transitions,
            &mut stream,
            max_steps,
        )?;
        let target_in_table = receipt["steps_to_hit"].as_u64() == Some(0);
        walk_receipts.push(receipt.clone());
        if hits.is_empty() {
            checks.push(json!({
                "target": coordinate_json(holdout.target),
                "verified": false,
                "target_in_base": false,
                "target_is_generator": false,
                "target_in_table": false,
                "walk": receipt,
            }));
            continue;
        }
        for hit in hits {
            let verification_start = snapshot(instance);
            let relation_verified = instance.curve.verify_linear_relation(&hit.geometric);
            verification_receipts.push(json!({
                "sum_check": relation_verified,
                "semaev_zero": hit.semaev_zero,
                "counters": counter_json(delta_since(instance, verification_start), 0),
            }));
            instance.curve.field.counts = verification_start.0;
            instance.curve.group_counts = verification_start.1;
            if !relation_verified || !hit.semaev_zero {
                return Err("descent relation failed independent point/Semaev verification".into());
            }
            let rhs = hit.matrix_row.iter().zip(logs).fold(0, |sum, (&a, &b)| {
                add_mod(sum, mul_mod(a, b, instance.n), instance.n)
            });
            let scalar = sub_mod(rhs, hit.geometric.alpha, instance.n);
            let verified = instance.curve.scalar_mul(target, 1)
                == instance
                    .curve
                    .scalar_mul(AffinePoint::Affine(instance.generator), scalar);
            if verified {
                solved.insert(holdout.target, scalar);
            }
            checks.push(json!({
                "target": coordinate_json(holdout.target),
                "verified": verified,
                "target_in_base": false,
                "target_is_generator": false,
                "target_in_table": target_in_table,
                "steps_to_hit": receipt["steps_to_hit"],
                "descent_scalar_c": hit.geometric.alpha,
                "scalar_check": verified,
                "walk": receipt,
                "target_scalar_not_used_by_solver": true,
            }));
        }
    }
    let walk_totals = aggregate_walk_receipts(&walk_receipts);
    let probes = walk_totals["probes"].as_u64().unwrap_or(0);
    log.emit(json!({
        "record": "descent_certificate",
        "arm": arm.name(),
        "checks": checks,
        "relation_verification": verification_receipts,
        "probes": probes,
        "S3": counter_json(delta_since(instance, start), probes),
        "stream": stream.receipt(),
    }));
    Ok(solved)
}

struct ReplayLog {
    lines: Vec<String>,
}

impl ReplayLog {
    fn new() -> Self {
        Self { lines: Vec::new() }
    }

    fn emit(&mut self, mut value: Value) {
        value
            .as_object_mut()
            .expect("record object")
            .insert("protocol".into(), PROTOCOL_LABEL.into());
        let line = serde_json::to_string(&value).expect("canonical JSON serialization");
        println!("{line}");
        self.lines.push(line);
    }

    fn root(&self) -> String {
        replay_chain_root(&self.lines)
    }

    fn finish(mut self) -> Vec<String> {
        let root = self.root();
        let event_count = self.lines.len();
        self.emit(json!({
            "record": "replay_certificate",
            "format": "sefic-jsonl-v1.3",
            "blake3_root": root,
            "event_count": event_count,
        }));
        self.lines
    }
}

fn replay_chain_root(lines: &[String]) -> String {
    let mut state = blake3::hash(b"sefic-jsonl-v1.3");
    for line in lines {
        let mut input = Vec::with_capacity(32 + 8 + line.len());
        input.extend_from_slice(state.as_bytes());
        input.extend_from_slice(&(line.len() as u64).to_le_bytes());
        input.extend_from_slice(line.as_bytes());
        state = blake3::hash(&input);
    }
    state.to_hex().to_string()
}

fn verify_replay_jsonl(text: &str) -> Result<Value, String> {
    let lines: Vec<&str> = text.lines().collect();
    let Some(last) = lines.last() else {
        return Err("empty replay".into());
    };
    let certificate: Value = serde_json::from_str(last).map_err(|e| e.to_string())?;
    if certificate["record"] != "replay_certificate" {
        return Err("last record is not a replay certificate".into());
    }
    if certificate["event_count"].as_u64() != Some((lines.len() - 1) as u64) {
        return Err("replay event count mismatch".into());
    }
    let mut completed_lines = Vec::new();
    let mut pair_count = 0_usize;
    let mut rank_count = 0_usize;
    for line in &lines[..lines.len() - 1] {
        completed_lines.push((*line).to_string());
        let value: Value = serde_json::from_str(line).map_err(|e| e.to_string())?;
        if value["protocol"] != PROTOCOL_LABEL {
            return Err("missing or incorrect v1.3 protocol label".into());
        }
        if serde_json::to_string(&value).map_err(|e| e.to_string())? != *line {
            return Err("non-canonical JSON record".into());
        }
        if value["stream"].is_object() {
            let stream = &value["stream"];
            let draws = stream["draws"].as_u64().ok_or("missing stream draws")?;
            let bytes = stream["bytes"].as_u64().ok_or("missing stream bytes")?;
            let candidates = stream["candidates"].as_u64().ok_or("missing candidates")?;
            let mod_rejections = stream["mod_rejections"]
                .as_u64()
                .ok_or("missing modular rejections")?;
            if bytes != 8 * draws || draws != candidates + mod_rejections {
                return Err("stream accounting identity failed".into());
            }
            if value["record"] == "descent_certificate"
                && stream["context"]
                    .as_str()
                    .is_some_and(|context| context.contains("/holdout/"))
            {
                return Err("descent used holdout stream".into());
            }
        }
        match value["record"].as_str() {
            Some("pair_table_certificate") => {
                let mechanism: Mechanism = serde_json::from_value(value["mechanism"].clone())
                    .map_err(|e| e.to_string())?;
                let n = value["base_x_classes"]
                    .as_u64()
                    .ok_or("missing pair base size")? as usize;
                let arm_str = value["arm"].as_str();
                let is_r0 = arm_str == Some("R0");
                let folded = matches!(arm_str, Some("OI" | "T"));
                let expected = if is_r0 {
                    2 * n * n
                } else {
                    expected_pair_count(mechanism, n, folded)
                };
                let expected_unknowns = if is_r0 {
                    2 * n
                } else if folded {
                    folded_orbit_count(mechanism, n)
                } else {
                    n
                };
                if value["entries"].as_u64() != Some(expected as u64)
                    || value["expected_entries"].as_u64() != Some(expected as u64)
                    || value["unknowns"].as_u64() != Some(expected_unknowns as u64)
                    || value["exact_count_ok"] != true
                {
                    return Err("pair-count replay mismatch".into());
                }
                let (pair_rows, doubling_rows) = if is_r0 {
                    (0, 2 * n)
                } else {
                    match (mechanism, folded) {
                        (_, false) => (0, n),
                        (Mechanism::A, true) => (2 * n / 3, n / 3),
                        (Mechanism::B, true) => (n / 2, n / 2),
                    }
                };
                if value["fixed_entry_count"].as_u64() != Some(0)
                    || value["one_unknown_entries"]["pair"].as_u64() != Some(pair_rows as u64)
                    || value["one_unknown_entries"]["doubling"].as_u64()
                        != Some(doubling_rows as u64)
                    || value["distinct_keys"].as_u64() > Some(expected as u64)
                    || value["collisions_dropped"].as_u64() != Some(0)
                    || value["rank_table"].as_u64() != Some(expected_unknowns as u64)
                {
                    return Err("mechanism-neutral table replay mismatch".into());
                }
                pair_count += 1;
            }
            Some("rank_certificate") => {
                let rank: RankCertificate = serde_json::from_value(value["certificate"].clone())
                    .map_err(|e| e.to_string())?;
                verify_rank_certificate(&rank)?;
                rank_count += 1;
            }
            _ => {}
        }
    }
    let actual = replay_chain_root(&completed_lines);
    if Some(actual.as_str()) != certificate["blake3_root"].as_str() {
        return Err("BLAKE3 replay root mismatch".into());
    }
    Ok(json!({
        "verified": true,
        "pair_certificates": pair_count,
        "rank_certificates": rank_count,
        "blake3_root": actual,
    }))
}

fn blocked_gaps(log: &mut ReplayLog, mechanism: Option<Mechanism>) {
    let common = [
        "Frozen 32-bit A/B instance generation: BLOCKED; pilot/toy instances below 2^31 are not the Cornacchia/twist 32-bit panel",
        "R0: draft's 2N full-point unknowns and 2N^2 raw entries need an exact enumeration convention",
        "peak memory and wall time: BLOCKED; only deterministic table payload bytes are certified by this non-benchmark driver",
        "statistical gates: 24..48-replicate confirmatory CIs, corrected power, censoring, and Holm-Bonferroni adjustment not executed",
        "full geometric replay: verifier recomputes pair counts, ranks, stream invariants and BLAKE3 root; serialized raw geometric relations are not yet persisted in JSONL",
    ];
    for reason in common {
        log.emit(json!({"record":"blocked", "mechanism": mechanism, "reason": reason}));
    }
}

/// Canonicalize a point for Pollard rho: negation class `{P, -P}` when
/// `use_automorphism == false`, or full automorphism class via the v1.3 §4.2
/// branch-free SLP when `use_automorphism == true`.
/// Returns `(canonical_point, scalar_multiplier_mod_n)`.
fn rho_canonicalize(
    instance: &mut PublicInstance,
    point: CoordinateTarget,
    use_automorphism: bool,
) -> (CoordinateTarget, u64) {
    if !use_automorphism {
        let ny = instance.curve.field.neg(point.y);
        if ny < point.y {
            (CoordinateTarget::new(point.x, ny), instance.n - 1)
        } else {
            (point, 1)
        }
    } else {
        let (canon, power, sign) = match instance.endomorphism {
            SpecialEndomorphism::J0 { zeta3, .. } => {
                instance.curve.canonical_rep_a_slp(zeta3, point)
            }
            SpecialEndomorphism::J1728 { i, .. } => instance.curve.canonical_rep_b_slp(i, point),
        };
        let lam_pow = mod_pow(instance.eigenvalue.lambda, power as u64, instance.n);
        let mult = if sign < 0 {
            sub_mod(0, lam_pow, instance.n)
        } else {
            lam_pow
        };
        (canon, mult)
    }
}

/// Matched multi-target Pollard rho (`RHO-neg` or `RHO-aut`) with r-adding walk
/// (`r = 32`), shared distinguished-point store (Kuhn-Struik), 2-cycle doubling
/// escape, and walk abort after `20 * 2^dp_bits` steps without a DP.
fn run_pollard_rho(
    instance: &mut PublicInstance,
    holdouts: &[Holdout],
    use_automorphism: bool,
    replicate: usize,
    dp_bits: u32,
    max_total_steps: usize,
    log: &mut ReplayLog,
) -> Result<BTreeMap<CoordinateTarget, u64>, String> {
    let arm_name = if use_automorphism {
        "RHO-aut"
    } else {
        "RHO-neg"
    };
    let start = snapshot(instance);
    let mut stream = public_stream(format!(
        "{}/{arm_name}/0/rho/{replicate}",
        instance.mechanism.context_name()
    ));
    let transitions = build_walk_transitions(instance, &mut stream)?;
    let dp_mask = (1_u64 << dp_bits) - 1;
    let abort_cap = 20_usize.saturating_mul(1_usize << dp_bits).max(64);
    let mut dp_store = BTreeMap::<CoordinateTarget, (u64, u64, usize)>::new();
    let mut solved = BTreeMap::<CoordinateTarget, u64>::new();
    let mut solved_by_idx = BTreeMap::<usize, u64>::new();
    let mut total_steps = 0_u64;
    let mut total_probes = 0_u64;
    let mut aborted_walks = 0_u64;
    let mut two_cycles_escaped = 0_u64;
    let mut walks_started = 0_u64;
    let mut per_target_stats = Vec::new();
    let g = AffinePoint::Affine(instance.generator);

    for (target_idx, holdout) in holdouts.iter().enumerate() {
        let target_start = snapshot(instance);
        let target_steps_start = total_steps;
        let target_probes_start = total_probes;
        let q_pt = AffinePoint::Affine(holdout.target);
        while !solved_by_idx.contains_key(&target_idx) && (total_steps as usize) < max_total_steps {
            walks_started += 1;
            let mut a = stream.below(instance.n).ok_or("zero order")?;
            let mut b = stream.below(instance.n - 1).ok_or("zero order")? + 1;
            let a_g = instance.curve.scalar_mul(g, a);
            let b_q = instance.curve.scalar_mul(q_pt, b);
            let mut current = instance.curve.add(a_g, b_q);
            let mut prev = AffinePoint::Infinity;
            let mut walk_steps = 0_usize;
            while walk_steps < abort_cap && (total_steps as usize) < max_total_steps {
                let Some(coords) = current.coordinates() else {
                    break;
                };
                let (canon, mult) = rho_canonicalize(instance, coords, use_automorphism);
                a = mul_mod(a, mult, instance.n);
                b = mul_mod(b, mult, instance.n);
                current = AffinePoint::Affine(canon);
                total_steps += 1;
                walk_steps += 1;
                if (canon.x & dp_mask) == 0 {
                    total_probes += 1;
                    if let Some(&(a_prev, b_prev, prev_idx)) = dp_store.get(&canon) {
                        let candidate = if prev_idx == target_idx {
                            let db = sub_mod(b, b_prev, instance.n);
                            if db != 0 {
                                let da = sub_mod(a_prev, a, instance.n);
                                Some(mul_mod(da, mod_pow(db, instance.n - 2, instance.n), instance.n))
                            } else {
                                None
                            }
                        } else if let Some(&s_prev) = solved_by_idx.get(&prev_idx) {
                            // a + b*s = a_prev + b_prev*s_prev (mod n)
                            if b != 0 {
                                let rhs = add_mod(
                                    a_prev,
                                    mul_mod(b_prev, s_prev, instance.n),
                                    instance.n,
                                );
                                let num = sub_mod(rhs, a, instance.n);
                                Some(mul_mod(num, mod_pow(b, instance.n - 2, instance.n), instance.n))
                            } else {
                                None
                            }
                        } else {
                            None
                        };
                        if let Some(s) = candidate {
                            let verify_start = snapshot(instance);
                            let ok = instance.curve.scalar_mul(g, s) == q_pt;
                            instance.curve.field.counts = verify_start.0;
                            instance.curve.group_counts = verify_start.1;
                            if ok {
                                solved.insert(holdout.target, s);
                                solved_by_idx.insert(target_idx, s);
                                break;
                            }
                        }
                    } else {
                        dp_store.insert(canon, (a, b, target_idx));
                    }
                    // Restart after hitting a distinguished point
                    break;
                }
                let branch = canon.x as usize % WALK_BRANCHES;
                let next = instance.curve.add(current, transitions.points[branch]);
                if next == prev {
                    two_cycles_escaped += 1;
                    prev = current;
                    current = instance.curve.double(current);
                    a = add_mod(a, a, instance.n);
                    b = add_mod(b, b, instance.n);
                } else {
                    prev = current;
                    current = next;
                    a = add_mod(a, transitions.scalars[branch], instance.n);
                }
            }
            if walk_steps >= abort_cap && !solved_by_idx.contains_key(&target_idx) {
                aborted_walks += 1;
            }
        }
        let target_probes = total_probes - target_probes_start;
        per_target_stats.push(json!({
            "target": coordinate_json(holdout.target),
            "verified": solved_by_idx.contains_key(&target_idx),
            "iterations": total_steps - target_steps_start,
            "probes": target_probes,
            "cost": counter_json(delta_since(instance, target_start), target_probes),
        }));
    }
    let class_size = if use_automorphism {
        instance.endomorphism.full_generic_size()
    } else {
        2
    };
    log.emit(json!({
        "record": "rho_certificate",
        "mechanism": instance.mechanism,
        "arm": arm_name,
        "class_size": class_size,
        "dp_bits": dp_bits,
        "walks_started": walks_started,
        "aborted_walks": aborted_walks,
        "two_cycles_escaped": two_cycles_escaped,
        "dp_stored": dp_store.len(),
        "iterations": total_steps,
        "probes": total_probes,
        "verified_holdouts": solved.len(),
        "required_holdouts": holdouts.len(),
        "per_target": per_target_stats,
        "total": counter_json(delta_since(instance, start), total_probes),
        "stream": stream.receipt(),
    }));
    Ok(solved)
}

/// GLV arithmetic arm (H_D2): compares Jacobian double-and-add vs GLV
/// interleaved Jacobian scalar multiplication over `count` stream scalars.
fn run_glv_arm(
    instance: &mut PublicInstance,
    count: usize,
    replicate: usize,
    log: &mut ReplayLog,
) -> Result<(), String> {
    let mut stream = public_stream(format!(
        "{}/GLV/0/glv/{replicate}",
        instance.mechanism.context_name()
    ));
    let mut scalars = Vec::with_capacity(count);
    for _ in 0..count {
        let s = stream.below(instance.n - 1).ok_or("zero order")? + 1;
        scalars.push(s);
    }
    let gen_start = snapshot(instance);
    let mut generic_results = Vec::with_capacity(count);
    for &s in &scalars {
        generic_results.push(instance.curve.scalar_mul_jacobian(instance.generator, s));
    }
    let gen_delta = delta_since(instance, gen_start);

    let glv_start = snapshot(instance);
    let mut all_verified = true;
    for (&s, &expected) in scalars.iter().zip(generic_results.iter()) {
        let got = instance
            .curve
            .glv_scalar_mul_jacobian(
                &instance.endomorphism,
                instance.generator,
                s,
                instance.eigenvalue,
            )
            .map_err(|e| e.to_string())?;
        all_verified &= got == expected;
    }
    let glv_delta = delta_since(instance, glv_start);
    if !all_verified {
        return Err("GLV scalar multiplication disagreed with Jacobian baseline".into());
    }
    log.emit(json!({
        "record": "glv_certificate",
        "mechanism": instance.mechanism,
        "count": count,
        "all_verified": all_verified,
        "generic_doublings": gen_delta.group.doublings,
        "glv_doublings": glv_delta.group.doublings,
        "generic": counter_json(gen_delta, 0),
        "glv": counter_json(glv_delta, 0),
        "stream": stream.receipt(),
    }));
    Ok(())
}

/// Deterministic pilot-scale instance in `p in [min_p, max_p)` so natural +
/// planted 6/6 out-of-base holdouts are feasible (`|G|/2 - |X_excl| >= 64`).
/// Explicitly `toy: true` (below the frozen 32-bit window `[2^31, 2^32)`).
fn pilot_instance_with_stream(
    mechanism: Mechanism,
    min_p: u64,
    max_p: u64,
    stream: &mut FrozenStream,
) -> Result<PublicInstance, String> {
    for p in min_p..max_p {
        if !is_prime_u64(p)
            || (mechanism == Mechanism::A && p % 3 != 1)
            || (mechanism == Mechanism::B && p % 4 != 1)
        {
            continue;
        }
        let offset = stream.below(p - 1).ok_or("zero range")? + 1;
        for idx in 0..p.min(64) {
            let coeff = (offset + idx - 1) % (p - 1) + 1;
            let (a, b) = match mechanism {
                Mechanism::A => (0, coeff),
                Mechanism::B => (coeff, 0),
            };
            let Ok(mut curve) = ShortWeierstrass::new(p, a, b) else {
                continue;
            };
            if mechanism == Mechanism::B {
                let mut f = curve.field.clone();
                let minus_a = f.sub(0, a);
                if f.sqrt(minus_a).is_some() {
                    continue;
                }
            }
            let order = exhaustive_order(&mut curve);
            let (n, h) = match mechanism {
                Mechanism::A if is_prime_u64(order) && order > 256 => (order, 1),
                Mechanism::B if order % 2 == 0 && is_prime_u64(order / 2) && order / 2 > 256 => {
                    (order / 2, 2)
                }
                _ => continue,
            };
            if let Some(generator) = first_generator(&mut curve, n, h) {
                return PublicInstance::new(mechanism, curve, n, h, generator);
            }
        }
    }
    Err("no pilot instance found in window".into())
}

/// Run a complete pilot-scale A or B panel with feasible 6/6 out-of-base
/// holdouts (4 natural + 2 planted if `SEFIC_PLANTED_SECRET` is set), all IC
/// arms (`NF`, `OC`, `OI`, `T`, `Rnd`), matched `RHO-neg` & `RHO-aut`, and GLV.
fn run_pilot_panel(
    mechanism: Mechanism,
    min_p: u64,
    size: usize,
    max_steps: usize,
    glv_count: usize,
) -> Result<(), String> {
    if size == 0 || size % mechanism.orbit_size() != 0 {
        return Err("size must be nonzero and divisible by orbit size".into());
    }
    let mut log = ReplayLog::new();
    log.emit(json!({
        "record": "manifest",
        "protocol": PROTOCOL_LABEL,
        "status": "v1.3 pilot-scale diagnostic (toy: true; below frozen 32-bit window)",
        "seed_manifest": SEED_CONTEXT,
        "public_master": PUBLIC_MASTER_HEX,
        "cipher": "BLAKE3 derive_key + ChaCha20 nonce=0 counter=0 via rand_chacha",
        "toy_not_frozen_32_bit_instance": true,
    }));
    let mut instance_stream =
        public_stream(format!("{}/shared/0/inst/0", mechanism.context_name()));
    let mut instance =
        pilot_instance_with_stream(mechanism, min_p, min_p + 512, &mut instance_stream)?;
    log.emit(json!({
        "record": "public_instance",
        "instance": instance.receipt(),
        "stream": instance_stream.receipt(),
        "order_certification": "exhaustive point count plus prime-order generator check",
    }));

    let class_token = match mechanism {
        Mechanism::A => "CA",
        Mechanism::B => "CB",
    };
    let mut base_stream = public_stream(format!(
        "{}/{class_token}/0/base/0",
        mechanism.context_name()
    ));
    let base_start = snapshot(&instance);
    let (base, base_receipt) =
        FactorBase::deterministic_closed(&mut instance, size, &mut base_stream)?;
    let base_counters = counter_json(delta_since(&instance, base_start), 0);
    let shared_base_audit = json!({
        "construction": base_receipt,
        "stream": base_stream.receipt(),
    });
    log.emit(json!({
        "record": "base_certificate",
        "base": base.points.iter().map(|&point| point_json(point)).collect::<Vec<_>>(),
        "construction": base_receipt,
        "shared_setup": base_counters,
        "stream": base_stream.receipt(),
    }));

    let random_size = size / mechanism.orbit_size();
    let mut random_stream = public_stream(format!("{}/Rnd/0/base/0", mechanism.context_name()));
    let (random_base, random_receipt) =
        FactorBase::deterministic(&mut instance, random_size, &mut random_stream)?;
    let random_base_audit = json!({
        "construction": random_receipt,
        "stream": random_stream.receipt(),
    });
    log.emit(json!({
        "record": "base_certificate",
        "arm": "Rnd",
        "base": random_base.points.iter().map(|&point| point_json(point)).collect::<Vec<_>>(),
        "construction": random_receipt,
        "stream": random_stream.receipt(),
        "base_digest": hex::encode(base_digest(&instance, Arm::Rnd, &random_base)),
    }));

    let base_excluded: BTreeSet<u64> = base
        .points
        .iter()
        .chain(random_base.points.iter())
        .map(|point| point.coordinates().expect("affine").x)
        .chain(std::iter::once(instance.generator.x))
        .collect();
    let mut holdout_stream =
        public_stream(format!("{}/shared/0/holdout/0", mechanism.context_name()));
    let (mut holdouts, rejections, holdouts_feasible) =
        natural_holdouts(&mut instance, 4, &base_excluded, &mut holdout_stream)?;
    if !holdouts_feasible {
        return Err("pilot instance unexpectedly failed holdout feasibility".into());
    }

    let mut planted = match std::env::var("SEFIC_PLANTED_SECRET") {
        Ok(secret) => Some(SecretPlantedGenerator::new(
            decode_32(&secret)?,
            format!("{}/shared/0/planted/0", mechanism.context_name()),
        )?),
        Err(_) => None,
    };
    let mut commitments = Vec::new();
    let mut accepted_targets: BTreeSet<u64> =
        holdouts.iter().map(|holdout| holdout.target.x).collect();
    let mut reveal_accepted = accepted_targets.clone();
    if let Some(generator) = &mut planted {
        for index in 0..2 {
            let commitment =
                generator.plant(&mut instance, index, &base_excluded, &mut accepted_targets)?;
            holdouts.push(Holdout {
                kind: "planted".into(),
                target: commitment.target,
                commitment: Some(commitment.commitment.clone()),
            });
            commitments.push(commitment);
        }
    }
    log.emit(json!({
        "record": "holdout_manifest",
        "holdouts": holdouts.iter().map(holdout_json).collect::<Vec<_>>(),
        "natural_rejections": rejections,
        "distinct_natural": holdouts.iter().filter(|holdout| holdout.kind == "natural").count(),
        "duplicate_natural_rejected": rejections.iter().filter(|rejection| rejection["reason"] == "duplicate").count(),
        "planted_count": commitments.len(),
        "holdouts_feasible": holdouts_feasible,
        "stream": holdout_stream.receipt(),
        "planting": {
            "count": commitments.len(),
            "key_id": if planted.is_some() { "SEFIC_PLANTED_SECRET" } else { "none" },
            "sealed": planted.is_some(),
            "revealed": false,
        },
        "planted_stream": planted.as_ref().map(|generator| generator.plant_stream.receipt()),
    }));

    let mut results = Vec::new();
    for arm in [Arm::Nf, Arm::Oc, Arm::Oi, Arm::T, Arm::Rnd] {
        let arm_base = if arm == Arm::Rnd {
            random_base.clone()
        } else {
            base.clone()
        };
        let result = run_arm(
            &mut instance,
            arm_base,
            arm,
            if arm == Arm::Rnd {
                random_base_audit.clone()
            } else {
                shared_base_audit.clone()
            },
            &holdouts,
            0,
            max_steps,
            &mut log,
        )?;
        let complete_endpoint = holdouts.len() == 6
            && holdouts
                .iter()
                .all(|holdout| result.holdout_scalars.contains_key(&holdout.target));
        log.emit(json!({
            "record": if complete_endpoint { "endpoint_certificate" } else { "blocked" },
            "arm": arm.name(),
            "certified_native_rank": result.certificate.rank,
            "required_native_rank": result.certificate.columns,
            "verified_holdouts": result.holdout_scalars.len(),
            "required_holdouts": 6,
            "status": if complete_endpoint { "E*_arm" } else { "BLOCKED: incomplete six-target endpoint" },
        }));
        results.push(result);
    }

    // Same-base compatibility class agreement (OC, OI, T)
    let compatible: Vec<_> = results
        .iter()
        .filter(|result| matches!(result.arm, Arm::Oc | Arm::Oi | Arm::T))
        .collect();
    if let Some(first) = compatible.first() {
        for other in &compatible[1..] {
            if first.base.points != other.base.points || first.common_logs != other.common_logs {
                return Err("quarantined same-base compatibility failure".into());
            }
        }
        if let Some(folded) = compatible.iter().find(|result| result.arm.folded()) {
            let representatives = unknown_representatives(&mut instance, &folded.base)?;
            let per_unknown: Vec<_> = representatives
                .iter()
                .map(|rep| {
                    let values: Vec<_> = compatible
                        .iter()
                        .map(|result| {
                            json!({
                                "arm": result.arm.name(),
                                "value": result.common_logs.get(&rep.x),
                            })
                        })
                        .collect();
                    json!({"rep": coordinate_json(*rep), "values_by_arm": values})
                })
                .collect();
            log.emit(json!({
                "record": "fold_agreement",
                "class": class_token,
                "members": compatible.iter().map(|result| result.arm.name()).collect::<Vec<_>>(),
                "U_fold": representatives.len(),
                "common_rank": folded.certificate.rank,
                "per_unknown": per_unknown,
                "status": "agree",
            }));
        }
    }

    // Matched Pollard rho (RHO-neg and RHO-aut) on the exact same holdouts
    let dp_bits = 2_u32;
    let rho_neg = run_pollard_rho(&mut instance, &holdouts, false, 0, dp_bits, 200_000, &mut log)?;
    let rho_aut = run_pollard_rho(&mut instance, &holdouts, true, 0, dp_bits, 200_000, &mut log)?;
    if rho_neg != rho_aut {
        return Err("RHO-neg and RHO-aut holdout solutions disagreed".into());
    }
    if let Some(oi) = results.iter().find(|r| r.arm == Arm::Oi) {
        if oi.holdout_scalars != rho_aut {
            return Err("OI and RHO-aut holdout solutions disagreed".into());
        }
    }

    // GLV arithmetic arm (H_D2)
    run_glv_arm(&mut instance, glv_count, 0, &mut log)?;

    // Freeze outputs before revealing any planted secrets
    let output_root = log.root();
    log.emit(json!({"record": "solver_outputs_frozen", "blake3_root": output_root}));
    if let Some(generator) = &mut planted {
        for commitment in &commitments {
            let reveal =
                generator.reveal(&instance, commitment, &base_excluded, &mut reveal_accepted)?;
            let solver_scalar = rho_aut.get(&commitment.target).copied();
            log.emit(json!({
                "record": "planted_reveal",
                "reveal": reveal,
                "matches_solver": solver_scalar == Some(reveal.scalar),
                "revealed_after_output_freeze": true,
            }));
        }
    }
    blocked_gaps(&mut log, Some(mechanism));
    log.finish();
    Ok(())
}

/// Deterministic search for a valid Mechanism C curve over `F_p` (`p = 1 mod 3`)
/// with prime `n = N_3 / N_1`, `gcd(N_1, n) == 1`, `N_orb >= 3` divisible by 3,
/// and `N_raw >= 3` divisible by 3.
fn find_toy_c_curve(min_p: u64) -> Result<(u64, u64, u64), String> {
    find_c_curve_with_min_orb(min_p, 3)
}

fn find_c_curve_with_min_orb(min_p: u64, min_orb: usize) -> Result<(u64, u64, u64), String> {
    for p in min_p..min_p.saturating_add(256) {
        if !is_prime_u64(p) || p % 3 != 1 {
            continue;
        }
        for a in 1..p {
            for b in 1..p {
                let Ok(mut curve) = ShortWeierstrassFp3::new(p, a, b) else {
                    continue;
                };
                let (n1, _n3, n, _t) = curve.weil_orders();
                if !is_prime_u64(n) || gcd(n1, n) != 1 {
                    continue;
                }
                let n_orb = (1..p)
                    .filter(|&t| curve.lift_x(Fp3Element::new(0, t, 0)).is_some())
                    .count();
                let n_raw = (1..p)
                    .filter(|&t| curve.lift_x(Fp3Element::new(t, t, 0)).is_some())
                    .count();
                if n_orb >= min_orb && n_orb % 3 == 0 && n_raw >= min_orb && n_raw % 3 == 0 {
                    return Ok((p, a, b));
                }
            }
        }
    }
    Err("no valid toy C curve found".into())
}

/// Toy Mechanism C (`F_{p^3}`) Frobenius-invariant panel: verifies Burnside
/// `(N_orb^2 + 2*f_C)/3` pair count, `Raw` `N_raw^2`, `W_fix` structural rank 0
/// (`N_C1`), and `m = 3` relation verification with per-(target, k, sign) dedup.
fn run_toy_c_panel(p: u64, a: u64, b: u64) -> Result<Value, String> {
    let mut curve = ShortWeierstrassFp3::new(p, a, b).map_err(|e| e.to_string())?;
    let (n1, n3, n, trace) = curve.weil_orders();
    if !is_prime_u64(n) || gcd(n1, n) != 1 {
        return Err(format!("C curve over F_{p} does not satisfy prime n and gcd(N1,n)=1"));
    }
    let start_counts = curve.field.base.counts;
    let start_group = curve.group_counts;

    // W_fix = F_p: every lifted point lies in E(F_p) and is killed by N_1
    let mut fix_points = Vec::new();
    let mut fix_all_killed = true;
    for t in 1..p {
        if let Some(pt) = curve.lift_x(Fp3Element::from_fp(t)) {
            fix_all_killed &= curve.scalar_mul(pt, n1) == Fp3AffinePoint::Infinity;
            fix_points.push(pt);
        }
    }
    // W_orb = F_p * theta (pi-stable)
    let orb_points: Vec<_> = (1..p)
        .filter_map(|t| curve.lift_x(Fp3Element::new(0, t, 0)))
        .collect();
    // W_raw = F_p * (theta + 1) (not pi-stable)
    let raw_points: Vec<_> = (1..p)
        .filter_map(|t| curve.lift_x(Fp3Element::new(t, t, 0)))
        .collect();
    let n_orb = orb_points.len();
    let n_raw = raw_points.len();
    if n_orb == 0 || n_orb % 3 != 0 {
        return Err(format!("N_orb={n_orb} is not positive and divisible by 3"));
    }

    // Build Raw pair table: N_raw^2 entries
    let mut raw_entries = 0_usize;
    for (i, &p1) in raw_points.iter().enumerate() {
        let _ = curve.double(p1);
        raw_entries += 1;
        for &p2 in &raw_points[i + 1..] {
            let _ = curve.add(p1, p2);
            let neg_p2 = curve.neg(p2);
            let _ = curve.add(p1, neg_p2);
            raw_entries += 2;
        }
    }

    // Build Orb pair table: count f_C (entries with output x in F_p, i.e., pi-fixed)
    // and canonical pi-orbits of unordered signed pairs.
    let mut f_c = 0_usize;
    let mut canonical_orb_entries = BTreeSet::new();
    let mut orb_by_x = BTreeMap::<Fp3Element, Vec<usize>>::new();
    let mut orb_outputs = Vec::new();
    let point_idx: BTreeMap<_, _> = orb_points
        .iter()
        .enumerate()
        .map(|(i, &pt)| (pt, i))
        .collect();

    let canonical_pair_key = |curve: &mut ShortWeierstrassFp3,
                              terms: Vec<(Fp3AffinePoint, i64)>|
     -> Vec<(usize, i64)> {
        let mut best: Option<Vec<(usize, i64)>> = None;
        for power in 0..3 {
            let mut signed = Vec::new();
            for &(pt, coeff) in &terms {
                let mut img = pt;
                for _ in 0..power {
                    img = curve.frobenius_point(img);
                }
                let neg_img = curve.neg(img);
                let (idx, sgn) = if let Some(&idx) = point_idx.get(&img) {
                    (idx, 1_i64)
                } else {
                    (*point_idx.get(&neg_img).expect("orbit closed"), -1_i64)
                };
                signed.push((idx, coeff * sgn));
            }
            signed.sort_by_key(|t| t.0);
            if signed.first().is_some_and(|t| t.1 < 0) {
                for t in &mut signed {
                    t.1 = -t.1;
                }
            }
            if best.as_ref().is_none_or(|b| signed < *b) {
                best = Some(signed);
            }
        }
        best.unwrap()
    };

    let mut raw_orb_pairs = Vec::with_capacity(n_orb * n_orb);
    for (i, &p1) in orb_points.iter().enumerate() {
        let d = curve.double(p1);
        raw_orb_pairs.push((d, vec![(p1, 2)]));
        for &p2 in &orb_points[i + 1..] {
            let s = curve.add(p1, p2);
            raw_orb_pairs.push((s, vec![(p1, 1), (p2, 1)]));
            let np2 = curve.neg(p2);
            let diff = curve.add(p1, np2);
            raw_orb_pairs.push((diff, vec![(p1, 1), (p2, -1)]));
        }
    }
    for (output, terms) in raw_orb_pairs {
        if let Fp3AffinePoint::Affine { x, .. } = output {
            if x.is_in_fp() {
                f_c += 1;
            }
        }
        let key = canonical_pair_key(&mut curve, terms);
        if canonical_orb_entries.insert(key) {
            let entry_idx = orb_outputs.len();
            orb_outputs.push(output);
            if let Fp3AffinePoint::Affine { x, y } = output {
                let ((x_canon, _), _, _) = curve.field.canonical_rep_c_slp(x, y);
                orb_by_x.entry(x_canon).or_default().push(entry_idx);
            }
        }
    }
    let expected_orb_entries = (n_orb * n_orb + 2 * f_c) / 3;
    if canonical_orb_entries.len() != expected_orb_entries {
        return Err(format!(
            "C/Orb Burnside count mismatch: got {}, expected {expected_orb_entries} (N_orb={n_orb}, f_C={f_c})",
            canonical_orb_entries.len()
        ));
    }

    // Verify S_3 = 0 on a concrete m = 3 decomposition from Orb
    let mut m3_verified = false;
    let mut probes_counted = 0_u64;
    if let (Some(&p0), Some(&p1), Some(&p2)) =
        (orb_points.first(), orb_points.get(1), orb_points.get(2))
    {
        let p01 = curve.add(p0, p1);
        let r = curve.add(p01, p2);
        // Probe R - p2 across all 3 Frobenius images (3 probes, deduplicated)
        let neg_p2 = curve.neg(p2);
        let rem = curve.add(r, neg_p2);
        let mut reached = BTreeSet::new();
        let mut cur = rem;
        for _ in 0..3 {
            probes_counted += 1;
            if let Fp3AffinePoint::Affine { x, .. } = cur {
                if let Some(bucket) = orb_by_x.get(&x) {
                    reached.extend(bucket.iter().copied());
                }
            }
            cur = curve.frobenius_point(cur);
        }
        if !reached.is_empty() {
            if let (
                Fp3AffinePoint::Affine { x: x0, .. },
                Fp3AffinePoint::Affine { x: x1, .. },
                Fp3AffinePoint::Affine { x: x01, .. },
            ) = (p0, p1, curve.neg(p01))
            {
                m3_verified = curve.semaev_s3([x0, x1, x01]) == Fp3Element::ZERO;
            }
        }
    }

    let delta = CounterDelta {
        field: FieldOpCounts {
            multiplications: curve.field.base.counts.multiplications - start_counts.multiplications,
            squarings: curve.field.base.counts.squarings - start_counts.squarings,
            inversions: curve.field.base.counts.inversions - start_counts.inversions,
            additions: curve.field.base.counts.additions - start_counts.additions,
            subtractions: curve.field.base.counts.subtractions - start_counts.subtractions,
            negations: curve.field.base.counts.negations - start_counts.negations,
            square_roots: curve.field.base.counts.square_roots - start_counts.square_roots,
            legendre_tests: curve.field.base.counts.legendre_tests - start_counts.legendre_tests,
            sqrt_multiplications: curve.field.base.counts.sqrt_multiplications
                - start_counts.sqrt_multiplications,
            sqrt_squarings: curve.field.base.counts.sqrt_squarings - start_counts.sqrt_squarings,
        },
        group: GroupOpCounts {
            additions: curve.group_counts.additions - start_group.additions,
            doublings: curve.group_counts.doublings - start_group.doublings,
            negations: curve.group_counts.negations - start_group.negations,
            scalar_multiplications: curve.group_counts.scalar_multiplications
                - start_group.scalar_multiplications,
            endomorphism_evaluations: curve.group_counts.endomorphism_evaluations
                - start_group.endomorphism_evaluations,
        },
    };

    Ok(json!({
        "record": "c_panel_certificate",
        "protocol": PROTOCOL_LABEL,
        "mechanism": "C",
        "toy": true,
        "p": p,
        "a": a,
        "b": b,
        "c_non_cube": curve.field.c,
        "omega": curve.field.omega,
        "N1": n1,
        "N3": n3,
        "n": n,
        "trace": trace,
        "gcd_N1_n": gcd(n1, n),
        "N_orb": n_orb,
        "orb_unknowns": n_orb / 3,
        "f_C": f_c,
        "orb_entries": canonical_orb_entries.len(),
        "expected_orb_entries": expected_orb_entries,
        "burnside_exact_ok": canonical_orb_entries.len() == expected_orb_entries,
        "N_raw": n_raw,
        "raw_entries": raw_entries,
        "expected_raw_entries": n_raw * n_raw,
        "W_fix_points": fix_points.len(),
        "W_fix_all_killed_by_N1": fix_all_killed,
        "W_fix_G_rank": 0,
        "m3_probe_dedup_verified": m3_verified,
        "probes": probes_counted,
        "cost": counter_json(delta, probes_counted),
    }))
}

fn run_toy_panel(mechanism: Mechanism, size: usize, max_steps: usize) -> Result<(), String> {
    if size == 0 || size % mechanism.orbit_size() != 0 {
        return Err("size must be nonzero and divisible by the x-orbit size".into());
    }
    let mut log = ReplayLog::new();
    log.emit(json!({
        "record": "manifest",
        "protocol": PROTOCOL_LABEL,
        "status": "pre-v1.3 smoke test, superseded; toy build/replay checks only",
        "seed_manifest": SEED_CONTEXT,
        "public_master": PUBLIC_MASTER_HEX,
        "cipher": "BLAKE3 derive_key + ChaCha20 nonce=0 counter=0 via rand_chacha",
        "toy_not_frozen_32_bit_instance": true,
    }));
    let mut instance_stream =
        public_stream(format!("{}/shared/0/inst/0", mechanism.context_name()));
    let mut instance = toy_instance_with_stream(mechanism, &mut instance_stream)?;
    log.emit(json!({
        "record":"public_instance",
        "instance": instance.receipt(),
        "stream": instance_stream.receipt(),
        "order_certification": "exhaustive toy point count plus prime-order generator check",
    }));

    let class_token = match mechanism {
        Mechanism::A => "CA",
        Mechanism::B => "CB",
    };
    let mut base_stream = public_stream(format!(
        "{}/{class_token}/0/base/0",
        mechanism.context_name()
    ));
    let base_start = snapshot(&instance);
    let (base, base_receipt) =
        FactorBase::deterministic_closed(&mut instance, size, &mut base_stream)?;
    let base_counters = counter_json(delta_since(&instance, base_start), 0);
    let shared_base_audit = json!({
        "construction": base_receipt,
        "stream": base_stream.receipt(),
    });
    log.emit(json!({
        "record": "base_certificate",
        "base": base.points.iter().map(|&point| point_json(point)).collect::<Vec<_>>(),
        "construction": base_receipt,
        "shared_setup": base_counters,
        "stream": base_stream.receipt(),
    }));
    let random_size = size / mechanism.orbit_size();
    let mut random_stream = public_stream(format!("{}/Rnd/0/base/0", mechanism.context_name()));
    let (random_base, random_receipt) =
        FactorBase::deterministic(&mut instance, random_size, &mut random_stream)?;
    let random_base_audit = json!({
        "construction": random_receipt,
        "stream": random_stream.receipt(),
    });
    log.emit(json!({
        "record": "base_certificate",
        "arm": "Rnd",
        "base": random_base.points.iter().map(|&point| point_json(point)).collect::<Vec<_>>(),
        "construction": random_receipt,
        "stream": random_stream.receipt(),
        "base_digest": hex::encode(base_digest(&instance, Arm::Rnd, &random_base)),
    }));
    let base_excluded: BTreeSet<u64> = base
        .points
        .iter()
        .chain(random_base.points.iter())
        .map(|point| point.coordinates().expect("affine").x)
        .chain(std::iter::once(instance.generator.x))
        .collect();
    let mut holdout_stream =
        public_stream(format!("{}/shared/0/holdout/0", mechanism.context_name()));
    let (mut holdouts, rejections, holdouts_feasible) =
        natural_holdouts(&mut instance, 4, &base_excluded, &mut holdout_stream)?;
    if !holdouts_feasible {
        log.emit(json!({
            "record": "blocked",
            "reason": "holdout_infeasible: fewer than 64 out-of-base G x-classes",
            "S3": "not run",
            "E*": "0/6",
        }));
    }

    let mut planted = if holdouts_feasible {
        match std::env::var("SEFIC_PLANTED_SECRET") {
            Ok(secret) => Some(SecretPlantedGenerator::new(
                decode_32(&secret)?,
                format!("{}/shared/0/planted/0", mechanism.context_name()),
            )?),
            Err(_) => None,
        }
    } else {
        None
    };
    let mut commitments = Vec::new();
    let mut accepted_targets: BTreeSet<u64> =
        holdouts.iter().map(|holdout| holdout.target.x).collect();
    let mut reveal_accepted = accepted_targets.clone();
    if let Some(generator) = &mut planted {
        for index in 0..2 {
            let commitment =
                generator.plant(&mut instance, index, &base_excluded, &mut accepted_targets)?;
            holdouts.push(Holdout {
                kind: "planted".into(),
                target: commitment.target,
                commitment: Some(commitment.commitment.clone()),
            });
            commitments.push(commitment);
        }
    }
    log.emit(json!({
        "record": "holdout_manifest",
        "holdouts": holdouts.iter().map(holdout_json).collect::<Vec<_>>(),
        "natural_rejections": rejections,
        "distinct_natural": holdouts.iter().filter(|holdout| holdout.kind == "natural").count(),
        "duplicate_natural_rejected": rejections.iter().filter(|rejection| rejection["reason"] == "duplicate").count(),
        "planted_count": commitments.len(),
        "holdouts_feasible": holdouts_feasible,
        "stream": holdout_stream.receipt(),
        "planting": {
            "count": commitments.len(),
            "key_id": if planted.is_some() { "SEFIC_PLANTED_SECRET" } else { "none" },
            "sealed": planted.is_some(),
            "revealed": false,
        },
        "planted_stream": planted.as_ref().map(|generator| generator.plant_stream.receipt()),
    }));

    let mut results = Vec::new();
    for arm in [Arm::Nf, Arm::Oc, Arm::Oi, Arm::T, Arm::Rnd] {
        let arm_base = if arm == Arm::Rnd {
            random_base.clone()
        } else {
            base.clone()
        };
        match run_arm(
            &mut instance,
            arm_base,
            arm,
            if arm == Arm::Rnd {
                random_base_audit.clone()
            } else {
                shared_base_audit.clone()
            },
            &holdouts,
            0,
            max_steps,
            &mut log,
        ) {
            Ok(result) => {
                let complete_endpoint = holdouts.len() == 6
                    && holdouts
                        .iter()
                        .all(|holdout| result.holdout_scalars.contains_key(&holdout.target));
                log.emit(json!({
                    "record": if complete_endpoint { "endpoint_certificate" } else { "blocked" },
                    "arm": arm.name(),
                    "certified_native_rank": result.certificate.rank,
                    "required_native_rank": result.certificate.columns,
                    "verified_holdouts": result.holdout_scalars.len(),
                    "required_holdouts": 6,
                    "status": if complete_endpoint { "E*_arm" } else { "BLOCKED: incomplete six-target endpoint" },
                }));
                results.push(result);
            }
            Err(reason) => log.emit(json!({
                "record": "blocked",
                "arm": arm.name(),
                "reason": reason,
            })),
        }
    }

    // Only NF/OC/OI/T share this exact ordered base.  Rnd is intentionally
    // excluded from common-rank equality after the protocol review.
    let compatible: Vec<_> = results
        .iter()
        .filter(|result| matches!(result.arm, Arm::Oc | Arm::Oi | Arm::T))
        .collect();
    if let Some(first) = compatible.first() {
        for other in &compatible[1..] {
            let identical_base = first.base.points == other.base.points;
            let identical_logs = first.common_logs == other.common_logs;
            if !identical_base || !identical_logs {
                log.emit(json!({
                    "record": "implementation_failure_quarantined",
                    "reason": "same-base compatibility class mismatch",
                    "identical_ordered_base": identical_base,
                    "identical_quotient_logs": identical_logs,
                    "reference": first.arm.name(),
                    "other": other.arm.name(),
                }));
                blocked_gaps(&mut log, Some(mechanism));
                log.finish();
                return Err("quarantined same-base compatibility failure".into());
            }
        }
        if let Some(folded) = compatible.iter().find(|result| result.arm.folded()) {
            let representatives = unknown_representatives(&mut instance, &folded.base)?;
            let per_unknown: Vec<_> = representatives
                .iter()
                .map(|rep| {
                    let values: Vec<_> = compatible
                        .iter()
                        .map(|result| {
                            json!({
                                "arm": result.arm.name(),
                                "value": result.common_logs.get(&rep.x),
                            })
                        })
                        .collect();
                    json!({"rep": coordinate_json(*rep), "values_by_arm": values})
                })
                .collect();
            log.emit(json!({
                "record": "fold_agreement",
                "class": class_token,
                "members": compatible.iter().map(|result| result.arm.name()).collect::<Vec<_>>(),
                "U_fold": representatives.len(),
                "common_rank": folded.certificate.rank,
                "per_unknown": per_unknown,
                "status": "agree",
            }));
        }
    }
    if let (Some(oi), Some(t)) = (
        results.iter().find(|result| result.arm == Arm::Oi),
        results.iter().find(|result| result.arm == Arm::T),
    ) {
        let native_rank_difference = t.certificate.rank.saturating_sub(oi.certificate.rank);
        log.emit(json!({
            "record": "transport_rank_certificate",
            "native_rank_difference": native_rank_difference,
            "exactly_zero": native_rank_difference == 0,
            "note": "Per-hit transported-span increments are certified in T's rank record; no independent endpoint claim",
        }));
    }

    // Freeze every solver output before exposing any planted reveal.
    let output_root = log.root();
    log.emit(json!({"record":"solver_outputs_frozen", "blake3_root": output_root}));
    if let Some(generator) = &mut planted {
        for commitment in &commitments {
            let reveal =
                generator.reveal(&instance, commitment, &base_excluded, &mut reveal_accepted)?;
            let solver_scalar = results
                .iter()
                .find_map(|result| result.holdout_scalars.get(&commitment.target).copied());
            log.emit(json!({
                "record": "planted_reveal",
                "reveal": reveal,
                "matches_solver": solver_scalar == Some(reveal.scalar),
                "revealed_after_output_freeze": true,
            }));
        }
    }
    blocked_gaps(&mut log, Some(mechanism));
    log.finish();
    Ok(())
}

fn ln_gamma(z: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if z < 0.5 {
        std::f64::consts::PI.ln() - (std::f64::consts::PI * z).sin().ln() - ln_gamma(1.0 - z)
    } else {
        let z = z - 1.0;
        let mut x = COEFFS[0];
        for (i, &c) in COEFFS.iter().enumerate().skip(1) {
            x += c / (z + i as f64);
        }
        let t = z + 7.5;
        0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + x.ln()
    }
}

fn reg_inc_beta(x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let bt = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    let cf = |x: f64, a: f64, b: f64| -> f64 {
        let mut c = 1.0_f64;
        let mut d = 1.0 - (a + b) * x / (a + 1.0);
        if d.abs() < 1e-30 {
            d = 1e-30;
        }
        d = 1.0 / d;
        let mut h = d;
        for m in 1..=200 {
            let mf = m as f64;
            let num1 = mf * (b - mf) * x / ((a + 2.0 * mf - 1.0) * (a + 2.0 * mf));
            d = 1.0 + num1 * d;
            if d.abs() < 1e-30 {
                d = 1e-30;
            }
            c = 1.0 + num1 / c;
            if c.abs() < 1e-30 {
                c = 1e-30;
            }
            d = 1.0 / d;
            h *= d * c;
            let num2 = -(a + mf) * (a + b + mf) * x / ((a + 2.0 * mf) * (a + 2.0 * mf + 1.0));
            d = 1.0 + num2 * d;
            if d.abs() < 1e-30 {
                d = 1e-30;
            }
            c = 1.0 + num2 / c;
            if c.abs() < 1e-30 {
                c = 1e-30;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-12 {
                break;
            }
        }
        h
    };
    if x < (a + 1.0) / (a + b + 2.0) {
        bt * cf(x, a, b) / a
    } else {
        1.0 - bt * cf(1.0 - x, b, a) / b
    }
}

fn student_t_two_sided_p(t: f64, df: usize) -> f64 {
    if df == 0 || !t.is_finite() {
        return 1.0;
    }
    let dff = df as f64;
    let x = dff / (dff + t * t);
    reg_inc_beta(x, 0.5 * dff, 0.5).clamp(0.0, 1.0)
}

fn student_t_crit_95(df: usize) -> f64 {
    if df == 0 {
        return 1.959_963_984_54;
    }
    let mut lo = 0.0_f64;
    let mut hi = 64.0_f64;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if student_t_two_sided_p(mid, df) > 0.05 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

fn holm_bonferroni(p_values: &[f64]) -> Vec<f64> {
    let m = p_values.len();
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&i, &j| p_values[i].total_cmp(&p_values[j]));
    let mut adjusted = vec![1.0_f64; m];
    let mut running_max = 0.0_f64;
    for (rank, &idx) in order.iter().enumerate() {
        let mult = (m - rank) as f64;
        let val = (p_values[idx] * mult).min(1.0);
        running_max = running_max.max(val);
        adjusted[idx] = running_max;
    }
    adjusted
}

#[derive(Clone, Debug)]
struct PairedRatioStats {
    n_total: usize,
    n_defined: usize,
    n_censored: usize,
    geom_mean: f64,
    median: f64,
    sigma_hat: f64,
    t_ci_lo: f64,
    t_ci_hi: f64,
    boot_ci_lo: f64,
    boot_ci_hi: f64,
    p_gt_one: f64,
}

fn summarize_paired_ratios(name: &str, ratios: &[Option<f64>]) -> PairedRatioStats {
    let n_total = ratios.len();
    let mut defined: Vec<f64> = ratios
        .iter()
        .filter_map(|&v| v.filter(|x| x.is_finite() && *x > 0.0))
        .collect();
    let n_defined = defined.len();
    let n_censored = n_total - n_defined;
    if n_defined == 0 {
        return PairedRatioStats {
            n_total,
            n_defined: 0,
            n_censored,
            geom_mean: f64::NAN,
            median: f64::NAN,
            sigma_hat: f64::NAN,
            t_ci_lo: f64::NAN,
            t_ci_hi: f64::NAN,
            boot_ci_lo: f64::NAN,
            boot_ci_hi: f64::NAN,
            p_gt_one: 1.0,
        };
    }
    defined.sort_by(f64::total_cmp);
    let median = if n_defined % 2 == 1 {
        defined[n_defined / 2]
    } else {
        0.5 * (defined[n_defined / 2 - 1] + defined[n_defined / 2])
    };
    let logs: Vec<f64> = defined.iter().map(|&r| r.ln()).collect();
    let mean_log = logs.iter().sum::<f64>() / n_defined as f64;
    let geom_mean = mean_log.exp();
    let (sigma_hat, t_ci_lo, t_ci_hi, p_gt_one) = if n_defined >= 2 {
        let var = logs
            .iter()
            .map(|&x| (x - mean_log) * (x - mean_log))
            .sum::<f64>()
            / (n_defined - 1) as f64;
        let sd = var.sqrt();
        let se = sd / (n_defined as f64).sqrt();
        let crit = student_t_crit_95(n_defined - 1);
        let lo = (mean_log - crit * se).exp();
        let hi = (mean_log + crit * se).exp();
        let pgt = if se == 0.0 {
            if mean_log > 0.0 {
                0.0
            } else if mean_log < 0.0 {
                1.0
            } else {
                0.5
            }
        } else {
            let t = mean_log / se;
            let p2 = student_t_two_sided_p(t.abs(), n_defined - 1);
            if t >= 0.0 {
                0.5 * p2
            } else {
                1.0 - 0.5 * p2
            }
        };
        (sd, lo, hi, pgt)
    } else {
        (0.0, geom_mean, geom_mean, 0.5)
    };
    let mut bstream = public_stream(format!("stats/bootstrap/{name}/0/0"));
    let b_reps = 2000_usize;
    let mut boot_means = Vec::with_capacity(b_reps);
    for _ in 0..b_reps {
        let mut sum = 0.0_f64;
        for _ in 0..n_defined {
            let idx = bstream.below(n_defined as u64).unwrap() as usize;
            sum += logs[idx];
        }
        boot_means.push((sum / n_defined as f64).exp());
    }
    boot_means.sort_by(f64::total_cmp);
    let boot_ci_lo = boot_means[(0.025 * b_reps as f64) as usize];
    let boot_ci_hi = boot_means[((0.975 * b_reps as f64) as usize).min(b_reps - 1)];
    PairedRatioStats {
        n_total,
        n_defined,
        n_censored,
        geom_mean,
        median,
        sigma_hat,
        t_ci_lo,
        t_ci_hi,
        boot_ci_lo,
        boot_ci_hi,
        p_gt_one,
    }
}

fn gate_verdict_ge(stats: &PairedRatioStats, pred: f64, kill_k: f64) -> &'static str {
    if (stats.n_defined as f64) < 0.9 * (stats.n_total as f64) {
        return "inconclusive_censored";
    }
    if stats.t_ci_lo >= pred * 0.85 {
        "support"
    } else if stats.t_ci_hi < kill_k {
        "kill"
    } else {
        "inconclusive"
    }
}

fn gate_verdict_eq(stats: &PairedRatioStats, target: f64) -> &'static str {
    if (stats.n_defined as f64) < 0.9 * (stats.n_total as f64) {
        return "inconclusive_censored";
    }
    let lo = 0.91 * target;
    let hi = 1.10 * target;
    if stats.t_ci_lo >= lo && stats.t_ci_hi <= hi {
        "equivalence"
    } else if stats.t_ci_hi < lo || stats.t_ci_lo > hi {
        "fail"
    } else {
        "inconclusive"
    }
}

fn gate_verdict_e_rho(stats: &PairedRatioStats) -> &'static str {
    if (stats.n_defined as f64) < 0.9 * (stats.n_total as f64) {
        return "inconclusive_censored";
    }
    if stats.t_ci_hi <= 0.1 {
        "scoped_negative"
    } else if stats.t_ci_lo > 1.0 {
        "surprise_positive"
    } else {
        "inconclusive"
    }
}

fn fp3_rho_solve(
    curve: &mut ShortWeierstrassFp3,
    generator: Fp3AffinePoint,
    n: u64,
    lambda_pi: u64,
    targets: &[Fp3AffinePoint],
    use_frobenius: bool,
    replicate: usize,
    dp_bits: u32,
    max_steps: usize,
) -> Result<(Vec<u64>, u64, FieldOpCounts, u64), String> {
    let arm_name = if use_frobenius { "RHO-pi" } else { "RHO-neg" };
    let start_counts = curve.field.base.counts;
    let mut stream = public_stream(format!("C/{arm_name}/0/rho/{replicate}"));
    let mut step_scalars = [0_u64; WALK_BRANCHES];
    let mut step_points = [Fp3AffinePoint::Infinity; WALK_BRANCHES];
    for i in 0..WALK_BRANCHES {
        step_scalars[i] = stream.below(n).ok_or("zero order")?;
        step_points[i] = curve.scalar_mul(generator, step_scalars[i]);
    }
    let dp_mask = (1_u64 << dp_bits) - 1;
    let abort_cap = 20_usize.saturating_mul(1_usize << dp_bits).max(64);
    let mut dp_store = BTreeMap::<(Fp3Element, Fp3Element), (u64, u64, usize)>::new();
    let mut solved = vec![None; targets.len()];
    let mut total_iters = 0_u64;
    let mut total_probes = 0_u64;

    for (tidx, &q_pt) in targets.iter().enumerate() {
        while solved[tidx].is_none() && (total_iters as usize) < max_steps {
            let mut a = stream.below(n).ok_or("zero order")?;
            let mut b = stream.below(n - 1).ok_or("zero order")? + 1;
            let ag = curve.scalar_mul(generator, a);
            let bq = curve.scalar_mul(q_pt, b);
            let mut cur = curve.add(ag, bq);
            let mut prev = Fp3AffinePoint::Infinity;
            let mut wsteps = 0_usize;
            while wsteps < abort_cap && (total_iters as usize) < max_steps {
                let Fp3AffinePoint::Affine { x, y } = cur else {
                    break;
                };
                let (cx, cy, mult) = if use_frobenius {
                    let ((xc, yc), power, sign) = curve.field.canonical_rep_c_slp(x, y);
                    let lp = mod_pow(lambda_pi, power as u64, n);
                    let m = if sign < 0 { sub_mod(0, lp, n) } else { lp };
                    (xc, yc, m)
                } else {
                    let ny = curve.field.neg(y);
                    if ny < y {
                        (x, ny, n - 1)
                    } else {
                        (x, y, 1)
                    }
                };
                a = mul_mod(a, mult, n);
                b = mul_mod(b, mult, n);
                cur = Fp3AffinePoint::Affine { x: cx, y: cy };
                total_iters += 1;
                wsteps += 1;
                let key_hash = cx.c0 ^ cx.c1.rotate_left(7) ^ cx.c2.rotate_left(13);
                if (key_hash & dp_mask) == 0 {
                    total_probes += 1;
                    if let Some(&(a_prev, b_prev, prev_idx)) = dp_store.get(&(cx, cy)) {
                        let cand = if prev_idx == tidx {
                            let db = sub_mod(b, b_prev, n);
                            if db != 0 {
                                let da = sub_mod(a_prev, a, n);
                                Some(mul_mod(da, mod_pow(db, n - 2, n), n))
                            } else {
                                None
                            }
                        } else if let Some(s_prev) = solved[prev_idx] {
                            if b != 0 {
                                let rhs = add_mod(a_prev, mul_mod(b_prev, s_prev, n), n);
                                let num = sub_mod(rhs, a, n);
                                Some(mul_mod(num, mod_pow(b, n - 2, n), n))
                            } else {
                                None
                            }
                        } else {
                            None
                        };
                        if let Some(s) = cand {
                            let saved_c = curve.field.base.counts;
                            let saved_g = curve.group_counts;
                            let ok = curve.scalar_mul(generator, s) == q_pt;
                            curve.field.base.counts = saved_c;
                            curve.group_counts = saved_g;
                            if ok {
                                solved[tidx] = Some(s);
                                break;
                            }
                        }
                    } else {
                        dp_store.insert((cx, cy), (a, b, tidx));
                    }
                    break;
                }
                let branch = (key_hash as usize) % WALK_BRANCHES;
                let next = curve.add(cur, step_points[branch]);
                if next == prev {
                    prev = cur;
                    cur = curve.double(cur);
                    a = add_mod(a, a, n);
                    b = add_mod(b, b, n);
                } else {
                    prev = cur;
                    cur = next;
                    a = add_mod(a, step_scalars[branch], n);
                }
            }
        }
    }
    let end = curve.field.base.counts;
    let diff = FieldOpCounts {
        multiplications: end.multiplications - start_counts.multiplications,
        squarings: end.squarings - start_counts.squarings,
        inversions: end.inversions - start_counts.inversions,
        additions: end.additions - start_counts.additions,
        subtractions: end.subtractions - start_counts.subtractions,
        negations: end.negations - start_counts.negations,
        square_roots: end.square_roots - start_counts.square_roots,
        legendre_tests: end.legendre_tests - start_counts.legendre_tests,
        sqrt_multiplications: end.sqrt_multiplications - start_counts.sqrt_multiplications,
        sqrt_squarings: end.sqrt_squarings - start_counts.sqrt_squarings,
    };
    let out: Result<Vec<u64>, _> = solved
        .into_iter()
        .map(|o| o.ok_or_else(|| format!("C {arm_name} failed to solve all targets")))
        .collect();
    Ok((out?, total_iters, diff, total_probes))
}

fn run_arm_c_e2e(p: u64, a: u64, b: u64, replicate: usize) -> Result<Value, String> {
    let wall_start = Instant::now();
    let mut curve = ShortWeierstrassFp3::new(p, a, b).map_err(|e| e.to_string())?;
    let (n1, n3, n, trace) = curve.weil_orders();
    if !is_prime_u64(n) || gcd(n1, n) != 1 {
        return Err("invalid C curve orders".into());
    }
    let mut gen = None;
    for t in 1..p {
        if let Some(pt) = curve.lift_x(Fp3Element::new(0, t, 0)) {
            let g = curve.scalar_mul(pt, n1);
            if g != Fp3AffinePoint::Infinity && curve.scalar_mul(g, n) == Fp3AffinePoint::Infinity {
                gen = Some(g);
                break;
            }
        }
    }
    let gen = gen.ok_or("no C generator")?;
    let mut fn_f =
        cryptanalysis_suite::cryptanalysis::special_endomorphism_ic::CountedField::new(n)
            .map_err(|e| e.to_string())?;
    let t_mod = trace.rem_euclid(n as i64) as u64;
    let t2 = fn_f.sqr(t_mod);
    let four_p = (4 * p as u128 % n as u128) as u64;
    let disc = fn_f.sub(t2, four_p);
    let root = fn_f.sqrt(disc).ok_or("C frobenius eigenvalue root missing")?;
    let inv2 = fn_f.inv(2).ok_or("inv2")?;
    let s1 = fn_f.add(t_mod, root);
    let c1 = fn_f.mul(s1, inv2);
    let s2 = fn_f.sub(t_mod, root);
    let c2 = fn_f.mul(s2, inv2);
    let pi_g = curve.frobenius_point(gen);
    let lambda_pi = if curve.scalar_mul(gen, c1) == pi_g {
        c1
    } else if curve.scalar_mul(gen, c2) == pi_g {
        c2
    } else {
        return Err("C frobenius eigenvalue mismatch".into());
    };
    let lambda_pi_inv = mod_pow(lambda_pi, n - 2, n);

    let mut fix_count = 0_usize;
    let mut fix_all_killed = true;
    for t in 1..p {
        if let Some(pt) = curve.lift_x(Fp3Element::from_fp(t)) {
            fix_count += 1;
            fix_all_killed &= curve.scalar_mul(pt, n1) == Fp3AffinePoint::Infinity;
        }
    }
    if !fix_all_killed {
        return Err("W_fix point not killed by N_1".into());
    }

    let orb_pts: Vec<_> = (1..p)
        .filter_map(|t| curve.lift_x(Fp3Element::new(0, t, 0)))
        .collect();
    let raw_pts: Vec<_> = (1..p)
        .filter_map(|t| curve.lift_x(Fp3Element::new(t, t, 0)))
        .collect();
    let n_orb = orb_pts.len();
    let n_raw = raw_pts.len();
    if n_orb == 0 || n_orb % 3 != 0 || n_raw == 0 {
        return Err("C base sizes invalid".into());
    }

    let mut h_stream = public_stream(format!("C/shared/0/holdout/{replicate}"));
    let mut targets = Vec::new();
    let mut seen_x = BTreeSet::new();
    if let Fp3AffinePoint::Affine { x, .. } = gen {
        seen_x.insert(x);
    }
    for &pt in orb_pts.iter().chain(raw_pts.iter()) {
        if let Fp3AffinePoint::Affine { x, .. } = pt {
            seen_x.insert(x);
        }
    }
    while targets.len() < 4 {
        let x0 = h_stream.below(p).unwrap();
        let x1 = h_stream.below(p).unwrap();
        let x2 = h_stream.below(p).unwrap();
        let x = Fp3Element::new(x0, x1, x2);
        if let Some(pt) = curve.lift_x(x) {
            let q = curve.scalar_mul(pt, n1);
            if let Fp3AffinePoint::Affine { x: qx, .. } = q {
                if !seen_x.contains(&qx) {
                    seen_x.insert(qx);
                    targets.push(q);
                }
            }
        }
    }

    let mut run_c_ic = |pts: &[Fp3AffinePoint],
                        folded: bool,
                        arm_label: &str|
     -> Result<(Vec<u64>, u64, u64, u64, usize, usize, usize), String> {
        let start_c = curve.field.base.counts;
        let mut probes = 0_u64;
        let mut pt_map = BTreeMap::<Fp3AffinePoint, (usize, u64)>::new();
        let unknowns = if folded {
            let mut reps = BTreeMap::<Fp3Element, usize>::new();
            for &pt in pts {
                let Fp3AffinePoint::Affine { x, .. } = pt else {
                    continue;
                };
                let x1 = curve.field.frobenius(x);
                let x2 = curve.field.frobenius(x1);
                let rep_x = x.min(x1).min(x2);
                let col = match reps.get(&rep_x) {
                    Some(&c) => c,
                    None => {
                        let c = reps.len();
                        reps.insert(rep_x, c);
                        c
                    }
                };
                let rep_pt = *pts
                    .iter()
                    .find(|&&q| matches!(q, Fp3AffinePoint::Affine { x: qx, .. } if qx == rep_x))
                    .ok_or("C orb rep missing")?;
                let mut cur = rep_pt;
                for pow in 0..3 {
                    let neg_cur = curve.neg(cur);
                    let lp = mod_pow(lambda_pi, pow as u64, n);
                    pt_map.insert(cur, (col, lp));
                    pt_map.insert(neg_cur, (col, sub_mod(0, lp, n)));
                    cur = curve.frobenius_point(cur);
                }
            }
            reps.len()
        } else {
            for (i, &pt) in pts.iter().enumerate() {
                let neg_pt = curve.neg(pt);
                pt_map.insert(pt, (i, 1));
                pt_map.insert(neg_pt, (i, n - 1));
            }
            pts.len()
        };

        let mut f_c = 0_usize;
        let mut entries: Vec<(Fp3AffinePoint, Vec<u64>)> = Vec::new();
        let mut seen_keys = BTreeSet::<Vec<(usize, u64)>>::new();
        let mut by_x = BTreeMap::<Fp3Element, Vec<usize>>::new();
        for (i, &p1) in pts.iter().enumerate() {
            let mut pairs = vec![(curve.double(p1), vec![(p1, 2_i64)])];
            for &p2 in &pts[i + 1..] {
                let s = curve.add(p1, p2);
                let np2 = curve.neg(p2);
                let d = curve.add(p1, np2);
                pairs.push((s, vec![(p1, 1), (p2, 1)]));
                pairs.push((d, vec![(p1, 1), (p2, -1)]));
            }
            for (out, terms) in pairs {
                if folded {
                    if let Fp3AffinePoint::Affine { x, .. } = out {
                        if x.is_in_fp() {
                            f_c += 1;
                        }
                    }
                }
                let mut row = vec![0_u64; unknowns];
                for &(pt, coeff) in &terms {
                    let &(col, mult) = pt_map.get(&pt).ok_or("C term not mapped")?;
                    let mag = mul_mod(mult, coeff.unsigned_abs(), n);
                    let val = if coeff < 0 { sub_mod(0, mag, n) } else { mag };
                    row[col] = add_mod(row[col], val, n);
                }
                let mut canon_out = out;
                let mut canon_row = row;
                if folded {
                    if let Fp3AffinePoint::Affine { x, y } = out {
                        let ((xc, yc), power, sign) = curve.field.canonical_rep_c_slp(x, y);
                        canon_out = Fp3AffinePoint::Affine { x: xc, y: yc };
                        let lp = mod_pow(lambda_pi, power as u64, n);
                        let sc = if sign < 0 { sub_mod(0, lp, n) } else { lp };
                        for v in &mut canon_row {
                            *v = mul_mod(*v, sc, n);
                        }
                    }
                    let key: Vec<(usize, u64)> = canon_row
                        .iter()
                        .enumerate()
                        .filter(|(_, &v)| v != 0)
                        .map(|(idx, &v)| (idx, v))
                        .collect();
                    if !seen_keys.insert(key) {
                        if let Fp3AffinePoint::Affine { x, .. } = canon_out {
                            if by_x.contains_key(&x) {
                                continue;
                            }
                        }
                    }
                }
                let idx = entries.len();
                if let Fp3AffinePoint::Affine { x, .. } = canon_out {
                    by_x.entry(x).or_default().push(idx);
                }
                entries.push((canon_out, canon_row));
            }
        }
        let table_entries = entries.len();

        let mut w_stream = public_stream(format!("C/{arm_label}/0/walk/{replicate}"));
        let mut matrix: Vec<Vec<u64>> = Vec::new();
        let mut seen_rows = BTreeSet::<Vec<u64>>::new();
        let mut targets_processed = 0_u64;
        let mut la_m = 0_u64;
        let mut la_i = 0_u64;
        let mut la_a = 0_u64;
        let mut solution: Option<Vec<u64>> = None;
        let q_probes = if folded { 3 } else { 1 };
        let h_mod_n = n1 % n;

        let max_targets = if folded { 4096 } else { 16_384 };
        for _ in 0..max_targets {
            let alpha = w_stream.below(n).unwrap();
            let r_pt = curve.scalar_mul(gen, alpha);
            targets_processed += 1;
            let rhs_val = mul_mod(h_mod_n, alpha, n);
            let prev_rows = matrix.len();
            for &pk in pts {
                let &(k_col, k_mult) = pt_map.get(&pk).unwrap();
                for k_sign in [1_i64, -1_i64] {
                    let rem = if k_sign == 1 {
                        let npk = curve.neg(pk);
                        curve.add(r_pt, npk)
                    } else {
                        curve.add(r_pt, pk)
                    };
                    let mut cur = rem;
                    let mut reached = BTreeSet::new();
                    let mut probed = Vec::with_capacity(q_probes);
                    for _ in 0..q_probes {
                        probes += 1;
                        probed.push(cur);
                        if let Fp3AffinePoint::Affine { x, .. } = cur {
                            if let Some(bkt) = by_x.get(&x) {
                                reached.extend(bkt.iter().copied());
                            }
                        }
                        if folded {
                            cur = curve.frobenius_point(cur);
                        }
                    }
                    for eidx in reached {
                        let (e_out, e_row) = &entries[eidx];
                        'match_e: for (s_idx, &p_img) in probed.iter().enumerate() {
                            for sgn in [1_i64, -1_i64] {
                                let cand = if sgn == 1 { p_img } else { curve.neg(p_img) };
                                if cand != *e_out {
                                    continue;
                                }
                                let lp_inv = mod_pow(lambda_pi_inv, s_idx as u64, n);
                                let scale = if sgn < 0 {
                                    sub_mod(0, lp_inv, n)
                                } else {
                                    lp_inv
                                };
                                let mut full = vec![0_u64; unknowns + 1];
                                for c in 0..unknowns {
                                    full[c] = mul_mod(e_row[c], scale, n);
                                }
                                let k_val = if k_sign < 0 {
                                    sub_mod(0, k_mult, n)
                                } else {
                                    k_mult
                                };
                                full[k_col] = add_mod(full[k_col], k_val, n);
                                full[unknowns] = rhs_val;
                                if let Ok(Some(norm)) = normalize_row(&full, n) {
                                    if seen_rows.insert(norm.clone()) {
                                        matrix.push(norm);
                                    }
                                }
                                break 'match_e;
                            }
                        }
                    }
                }
            }
            if matrix.len() > prev_rows && matrix.len() >= unknowns {
                let cert = dense_rank_certificate(&matrix, unknowns, n)?;
                la_m += cert.counts.multiplications;
                la_i += cert.counts.inversions;
                la_a += cert.counts.additions;
                if cert.rank == unknowns {
                    solution = cert.solution;
                    break;
                }
            }
        }
        let logs = solution.ok_or_else(|| format!("C {arm_label} did not reach full rank"))?;
        for &pt in pts {
            let &(col, mult) = pt_map.get(&pt).unwrap();
            let log_val = mul_mod(logs[col], mult, n);
            let saved_c = curve.field.base.counts;
            let saved_g = curve.group_counts;
            let lhs = curve.scalar_mul(gen, log_val);
            let rhs = curve.scalar_mul(pt, n1);
            curve.field.base.counts = saved_c;
            curve.group_counts = saved_g;
            if lhs != rhs {
                return Err(format!("C {arm_label} base log verification failed"));
            }
        }
        let mut d_stream = public_stream(format!("C/{arm_label}/0/descent/{replicate}"));
        let mut solved_targets = Vec::with_capacity(targets.len());
        for &q_pt in &targets {
            let mut found_s = None;
            for _ in 0..4096 {
                let c_scalar = d_stream.below(n).unwrap();
                let cg = curve.scalar_mul(gen, c_scalar);
                let r_pt = curve.add(q_pt, cg);
                'kd: for &pk in pts {
                    let &(k_col, k_mult) = pt_map.get(&pk).unwrap();
                    for k_sign in [1_i64, -1_i64] {
                        let rem = if k_sign == 1 {
                            let npk = curve.neg(pk);
                            curve.add(r_pt, npk)
                        } else {
                            curve.add(r_pt, pk)
                        };
                        let mut cur = rem;
                        let mut reached = BTreeSet::new();
                        let mut probed = Vec::with_capacity(q_probes);
                        for _ in 0..q_probes {
                            probes += 1;
                            probed.push(cur);
                            if let Fp3AffinePoint::Affine { x, .. } = cur {
                                if let Some(bkt) = by_x.get(&x) {
                                    reached.extend(bkt.iter().copied());
                                }
                            }
                            if folded {
                                cur = curve.frobenius_point(cur);
                            }
                        }
                        for eidx in reached {
                            let (e_out, e_row) = &entries[eidx];
                            for (s_idx, &p_img) in probed.iter().enumerate() {
                                for sgn in [1_i64, -1_i64] {
                                    let cand = if sgn == 1 { p_img } else { curve.neg(p_img) };
                                    if cand != *e_out {
                                        continue;
                                    }
                                    let lp_inv = mod_pow(lambda_pi_inv, s_idx as u64, n);
                                    let scale = if sgn < 0 {
                                        sub_mod(0, lp_inv, n)
                                    } else {
                                        lp_inv
                                    };
                                    let mut sum_e = 0_u64;
                                    for col in 0..unknowns {
                                        let coeff = mul_mod(e_row[col], scale, n);
                                        sum_e = add_mod(sum_e, mul_mod(coeff, logs[col], n), n);
                                    }
                                    let k_val = if k_sign < 0 {
                                        sub_mod(0, k_mult, n)
                                    } else {
                                        k_mult
                                    };
                                    sum_e = add_mod(sum_e, mul_mod(k_val, logs[k_col], n), n);
                                    let h_inv = mod_pow(h_mod_n, n - 2, n);
                                    let s = sub_mod(mul_mod(sum_e, h_inv, n), c_scalar, n);
                                    let saved_c = curve.field.base.counts;
                                    let saved_g = curve.group_counts;
                                    let ok = curve.scalar_mul(gen, s) == q_pt;
                                    curve.field.base.counts = saved_c;
                                    curve.group_counts = saved_g;
                                    if ok {
                                        found_s = Some(s);
                                        break 'kd;
                                    }
                                }
                            }
                        }
                    }
                }
                if found_s.is_some() {
                    break;
                }
            }
            solved_targets.push(found_s.ok_or_else(|| format!("C {arm_label} descent failed"))?);
        }
        let end_c = curve.field.base.counts;
        let field_w60 = FieldOpCounts {
            multiplications: end_c.multiplications - start_c.multiplications,
            squarings: end_c.squarings - start_c.squarings,
            inversions: end_c.inversions - start_c.inversions,
            additions: end_c.additions - start_c.additions,
            subtractions: end_c.subtractions - start_c.subtractions,
            negations: end_c.negations - start_c.negations,
            square_roots: end_c.square_roots - start_c.square_roots,
            legendre_tests: end_c.legendre_tests - start_c.legendre_tests,
            sqrt_multiplications: end_c.sqrt_multiplications - start_c.sqrt_multiplications,
            sqrt_squarings: end_c.sqrt_squarings - start_c.sqrt_squarings,
        }
        .weighted_cost_x10(60, probes);
        let la_w60 = 10 * la_m + 600 * la_i + la_a;
        Ok((
            solved_targets,
            targets_processed,
            field_w60 + la_w60,
            la_m,
            unknowns,
            table_entries,
            f_c,
        ))
    };

    let (orb_sol, orb_t, orb_w60, orb_la_m, orb_u, orb_entries, f_c) =
        run_c_ic(&orb_pts, true, "Orb")?;
    let (raw_sol, raw_t, raw_w60, raw_la_m, raw_u, raw_entries, _) =
        run_c_ic(&raw_pts, false, "Raw")?;
    if orb_sol != raw_sol {
        return Err("C Orb and Raw target solutions disagreed".into());
    }

    let (rho_neg_sol, rho_neg_iters, rho_neg_c, rho_neg_probes) =
        fp3_rho_solve(&mut curve, gen, n, lambda_pi, &targets, false, replicate, 2, 100_000)?;
    let (rho_pi_sol, rho_pi_iters, rho_pi_c, rho_pi_probes) =
        fp3_rho_solve(&mut curve, gen, n, lambda_pi, &targets, true, replicate, 2, 100_000)?;
    if rho_neg_sol != orb_sol || rho_pi_sol != orb_sol {
        return Err("C RHO and IC target solutions disagreed".into());
    }
    let rho_neg_w60 = rho_neg_c.weighted_cost_x10(60, rho_neg_probes);
    let rho_pi_w60 = rho_pi_c.weighted_cost_x10(60, rho_pi_probes);

    Ok(json!({
        "record": "c_e2e_certificate",
        "protocol": PROTOCOL_LABEL,
        "p": p, "a": a, "b": b, "N1": n1, "N3": n3, "n": n,
        "targets_verified": 4,
        "Fix_points": fix_count, "Fix_rank": 0, "Fix_all_killed_by_N1": true,
        "Orb": {"unknowns": orb_u, "entries": orb_entries, "f_C": f_c, "targets_processed": orb_t, "S2_M": orb_la_m, "cold_W60_x10": orb_w60},
        "Raw": {"unknowns": raw_u, "entries": raw_entries, "targets_processed": raw_t, "S2_M": raw_la_m, "cold_W60_x10": raw_w60},
        "RHO-neg": {"iterations": rho_neg_iters, "W60_x10": rho_neg_w60},
        "RHO-pi": {"iterations": rho_pi_iters, "W60_x10": rho_pi_w60},
        "wall_ms": wall_start.elapsed().as_millis() as u64,
        "peak_rss_bytes": peak_rss_bytes(),
    }))
}

fn run_certify_32bit() -> Result<(), String> {
    let mut log = ReplayLog::new();
    let t0 = Instant::now();
    let mut cert_a = None;
    for p in (1_u64 << 31)..((1_u64 << 31) + 50_000) {
        if p % 3 == 1 && is_prime_u64(p) {
            if let Some(c) = find_certified_j0_curve(p, 1) {
                cert_a = Some(c);
                break;
            }
        }
    }
    let cert_a = cert_a.ok_or("no 32-bit A-inst found")?;
    let (la, ma) = cornacchia_j0(cert_a.p).ok_or("cornacchia_j0 failed")?;
    let mut cert_b = None;
    for p in (1_u64 << 31)..((1_u64 << 31) + 50_000) {
        if p % 4 == 1 && is_prime_u64(p) {
            if let Some(c) = find_certified_j1728_curve(p, 1) {
                cert_b = Some(c);
                break;
            }
        }
    }
    let cert_b = cert_b.ok_or("no 32-bit B-inst found")?;
    let (aa, ba) = cornacchia_j1728(cert_b.p).ok_or("cornacchia_j1728 failed")?;
    let a_unavail = find_unavailable_a_curve(1_u64 << 31, (1_u64 << 31) + 50_000)
        .ok_or("no 32-bit A-unavail")?;
    let b_null = find_unavailable_b_curve(1_u64 << 31, (1_u64 << 31) + 50_000)
        .ok_or("no 32-bit B-null")?;
    log.emit(json!({
        "record": "certified_32bit_manifest",
        "A_inst": {
            "p": cert_a.p, "a": cert_a.a, "b": cert_a.b, "n": cert_a.subgroup_order,
            "h": cert_a.cofactor, "L": la, "M": ma, "hasse_unique": cert_a.hasse_unique,
            "lambda": cert_a.eigenvalue.map(|e| e.lambda),
            "generator": coordinate_json(cert_a.generator),
        },
        "B_inst": {
            "p": cert_b.p, "a": cert_b.a, "b": cert_b.b, "n": cert_b.subgroup_order,
            "h": cert_b.cofactor, "A": aa, "B": ba, "hasse_unique": cert_b.hasse_unique,
            "mu": cert_b.eigenvalue.map(|e| e.lambda),
            "generator": coordinate_json(cert_b.generator),
        },
        "A_unavail": {
            "p": a_unavail.p, "n": a_unavail.subgroup_order, "h": a_unavail.cofactor,
            "hasse_unique": a_unavail.hasse_unique, "automorphism_refused": a_unavail.endomorphism.is_none(),
        },
        "B_null": {
            "p": b_null.p, "n": b_null.subgroup_order, "h": b_null.cofactor,
            "hasse_unique": b_null.hasse_unique, "automorphism_refused": b_null.endomorphism.is_none(),
        },
        "wall_ms": t0.elapsed().as_millis() as u64,
        "peak_rss_bytes": peak_rss_bytes(),
    }));
    log.finish();
    Ok(())
}

fn run_ladder(replicates: usize) -> Result<(), String> {
    let ladder_start = Instant::now();
    let rungs: &[(u32, u64, u64, usize, usize, u32)] = &[
        (10, 1009, 2000, 18, 16, 2),
        (12, 4099, 6000, 30, 28, 3),
        (14, 16381, 20000, 48, 44, 4),
        (16, 65537, 72000, 72, 64, 5),
    ];
    for &(bits, min_p, max_p, n_a, n_b, dp_bits) in rungs {
        for mechanism in [Mechanism::A, Mechanism::B] {
            let base_size = if mechanism == Mechanism::A { n_a } else { n_b };
            let rung_t0 = Instant::now();
            let mut h1_steps: Vec<Option<f64>> = Vec::new();
            let mut h1_w60: Vec<Option<f64>> = Vec::new();
            let mut h3_la_m: Vec<Option<f64>> = Vec::new();
            let mut n1_oc_w60: Vec<Option<f64>> = Vec::new();
            let mut hd1_rho_iters: Vec<Option<f64>> = Vec::new();
            let mut hd2_glv_dbls: Vec<Option<f64>> = Vec::new();
            let mut e_rho_vs_oi: Vec<Option<f64>> = Vec::new();
            let mut r0_vs_nf_w60: Vec<Option<f64>> = Vec::new();
            let mut fold_agreements = 0_usize;
            let mut transport_zero_count = 0_usize;
            let mut table_exact_count = 0_usize;

            let mut next_p = min_p;
            for rep in 0..replicates {
                let mut found = None;
                for p in next_p..max_p {
                    if !is_prime_u64(p) {
                        continue;
                    }
                    let cand = match mechanism {
                        Mechanism::A if p % 3 == 1 => find_certified_j0_curve(p, (rep as u64) + 1),
                        Mechanism::B if p % 4 == 1 => {
                            find_certified_j1728_curve(p, (rep as u64) + 1)
                        }
                        _ => None,
                    };
                    if let Some(c) = cand {
                        next_p = p + 1;
                        found = Some(c);
                        break;
                    }
                }
                let Some(cm) = found else {
                    break;
                };
                let curve = ShortWeierstrass::new(cm.p, cm.a, cm.b).map_err(|e| e.to_string())?;
                let mut instance = PublicInstance::new(
                    mechanism,
                    curve,
                    cm.subgroup_order,
                    cm.cofactor,
                    cm.generator,
                )?;
                let class_token = if mechanism == Mechanism::A { "CA" } else { "CB" };
                let mut b_stream = public_stream(format!(
                    "{}/{class_token}/{rep}/base/{rep}",
                    mechanism.context_name()
                ));
                let Ok((base, _)) =
                    FactorBase::deterministic_closed(&mut instance, base_size, &mut b_stream)
                else {
                    h1_steps.push(None);
                    continue;
                };
                let mut excl: BTreeSet<u64> = base
                    .points
                    .iter()
                    .map(|p| p.coordinates().unwrap().x)
                    .collect();
                excl.insert(instance.generator.x);
                let mut h_stream = public_stream(format!(
                    "{}/shared/{rep}/holdout/{rep}",
                    mechanism.context_name()
                ));
                let Ok((holdouts, _, true)) =
                    natural_holdouts(&mut instance, 4, &excl, &mut h_stream)
                else {
                    h1_steps.push(None);
                    continue;
                };

                let mut qlog = ReplayLog::new();
                let run_quiet_arm = |inst: &mut PublicInstance,
                                     arm: Arm|
                 -> Result<(ArmResult, u64, u64, u64, u64, usize), String> {
                    let s0_t = snapshot(inst);
                    let table = build_pair_table(inst, &base, arm)?;
                    let s0_w60 = delta_since(inst, s0_t).field.weighted_cost_x10(60, 0);
                    let s1_t = snapshot(inst);
                    let mut w_stream = public_stream(format!(
                        "{}/{}/{rep}/walk/{rep}",
                        inst.mechanism.context_name(),
                        arm.name()
                    ));
                    let transitions = build_walk_transitions(inst, &mut w_stream)?;
                    let mut matrix = Vec::new();
                    let mut row_ids = BTreeSet::new();
                    let mut norm_map = BTreeMap::new();
                    let mut steps_tot = 0_u64;
                    let mut probes_tot = 0_u64;
                    let mut inc_la = LaCounts::default();
                    let mut t_new = 0_u64;
                    if arm.is_r0() {
                        let nb = base.len();
                        for i in 0..nb {
                            let mut id_row = vec![0_u64; table.unknowns + 1];
                            id_row[i] = 1;
                            id_row[nb + i] = 1;
                            let rid = row_id_v13(inst, arm, &base, &id_row);
                            row_ids.insert(rid);
                            norm_map.insert(id_row[..table.unknowns].to_vec(), 0);
                            matrix.push(id_row);
                        }
                    }
                    let cap = table.unknowns.saturating_mul(6).saturating_add(32);
                    let mut cert_opt = None;
                    for _ in 0..cap {
                        let (hits, rec) = walk_to_table(
                            inst,
                            &table,
                            arm,
                            AffinePoint::Affine(inst.generator),
                            0,
                            &transitions,
                            &mut w_stream,
                            65_536,
                        )?;
                        steps_tot += rec["steps"].as_u64().unwrap_or(0);
                        probes_tot += rec["probes"].as_u64().unwrap_or(0);
                        for hit in hits {
                            let mut row = hit.matrix_row;
                            row.push(hit.geometric.alpha);
                            let mut cands = vec![(row, false)];
                            if arm == Arm::T {
                                let mult = match inst.mechanism {
                                    Mechanism::A => sub_mod(1, inst.eigenvalue.lambda, inst.n),
                                    Mechanism::B => add_mod(1, inst.eigenvalue.lambda, inst.n),
                                };
                                let tr = cands[0]
                                    .0
                                    .iter()
                                    .map(|&v| mul_mod(v, mult, inst.n))
                                    .collect();
                                cands.push((tr, true));
                            }
                            for (cand, is_tr) in cands {
                                if let Ok(Some(norm)) = normalize_row(&cand, inst.n) {
                                    let cols = norm.len() - 1;
                                    if let Some(&prev) = norm_map.get(&norm[..cols]) {
                                        if prev != norm[cols] {
                                            return Err("inconsistent row".into());
                                        }
                                    } else {
                                        norm_map.insert(norm[..cols].to_vec(), norm[cols]);
                                    }
                                    let rid = row_id_v13(inst, arm, &base, &norm);
                                    if row_ids.insert(rid) {
                                        if is_tr {
                                            t_new += 1;
                                        }
                                        matrix.push(norm);
                                    }
                                }
                            }
                        }
                        if matrix.len() >= table.unknowns {
                            let c = dense_rank_certificate(&matrix, table.unknowns, inst.n)?;
                            if c.rank == table.unknowns {
                                cert_opt = Some(c);
                                break;
                            }
                            inc_la.multiplications += c.counts.multiplications;
                            inc_la.inversions += c.counts.inversions;
                            inc_la.additions += c.counts.additions;
                        }
                    }
                    let cert = cert_opt.ok_or("rank_cap")?;
                    if arm == Arm::T && t_new != 0 {
                        return Err("transport_new_rows != 0".into());
                    }
                    let s1_w60 = delta_since(inst, s1_t)
                        .field
                        .weighted_cost_x10(60, probes_tot);
                    let la_m = cert.counts.multiplications + inc_la.multiplications;
                    let la_i = cert.counts.inversions + inc_la.inversions;
                    let la_a = cert.counts.additions + inc_la.additions;
                    let s2_w60 = 10 * la_m + 600 * la_i + la_a;
                    let logs = cert.solution.clone().unwrap();
                    let common = quotient_logs(inst, &base, arm, &logs)?;
                    let s3_t = snapshot(inst);
                    let mut d_stream = public_stream(format!(
                        "{}/{}/{rep}/descent/{rep}",
                        inst.mechanism.context_name(),
                        arm.name()
                    ));
                    let mut s3_probes = 0_u64;
                    let mut solved = BTreeMap::new();
                    for h in &holdouts {
                        let tgt = AffinePoint::Affine(h.target);
                        let (hits, rec) = walk_to_table(
                            inst,
                            &table,
                            arm,
                            tgt,
                            1,
                            &transitions,
                            &mut d_stream,
                            65_536,
                        )?;
                        s3_probes += rec["probes"].as_u64().unwrap_or(0);
                        if let Some(hit) = hits.first() {
                            let rhs = hit.matrix_row.iter().zip(&logs).fold(0, |s, (&a, &b)| {
                                add_mod(s, mul_mod(a, b, inst.n), inst.n)
                            });
                            let sc = sub_mod(rhs, hit.geometric.alpha, inst.n);
                            let v_t = snapshot(inst);
                            let ok =
                                inst.curve.scalar_mul(AffinePoint::Affine(inst.generator), sc)
                                    == tgt;
                            inst.curve.field.counts = v_t.0;
                            inst.curve.group_counts = v_t.1;
                            if ok {
                                solved.insert(h.target, sc);
                            }
                        }
                    }
                    if solved.len() != holdouts.len() {
                        return Err("descent_incomplete".into());
                    }
                    let s3_w60 = delta_since(inst, s3_t).field.weighted_cost_x10(60, s3_probes);
                    Ok((
                        ArmResult {
                            arm,
                            base: base.clone(),
                            certificate: cert,
                            common_logs: common,
                            holdout_scalars: solved,
                        },
                        steps_tot,
                        s1_w60,
                        la_m,
                        s0_w60 + s1_w60 + s2_w60 + s3_w60,
                        table.entries.len(),
                    ))
                };

                let nf = run_quiet_arm(&mut instance, Arm::Nf);
                let oc = run_quiet_arm(&mut instance, Arm::Oc);
                let oi = run_quiet_arm(&mut instance, Arm::Oi);
                let tr = run_quiet_arm(&mut instance, Arm::T);
                if bits == 10 {
                    if let (Ok((_, _, _, _, r0_tot, _)), Ok((_, _, _, _, nf_tot, _))) =
                        (run_quiet_arm(&mut instance, Arm::R0), &nf)
                    {
                        r0_vs_nf_w60.push(Some(r0_tot as f64 / *nf_tot as f64));
                    }
                }

                let mut rho_neg_iters = None;
                let mut rho_aut_w60 = None;
                let mut rho_aut_iters = None;
                let rho_cap = (instance.n as usize).saturating_mul(20).max(200_000);
                if let Ok(s_neg) =
                    run_pollard_rho(&mut instance, &holdouts, false, rep, dp_bits, rho_cap, &mut qlog)
                {
                    if s_neg.len() == holdouts.len() {
                        if let Some(last) = qlog
                            .lines
                            .last()
                            .and_then(|l| serde_json::from_str::<Value>(l).ok())
                        {
                            rho_neg_iters = last["iterations"].as_u64();
                        }
                    }
                }
                if let Ok(s_aut) =
                    run_pollard_rho(&mut instance, &holdouts, true, rep, dp_bits, rho_cap, &mut qlog)
                {
                    if s_aut.len() == holdouts.len() {
                        if let Some(last) = qlog
                            .lines
                            .last()
                            .and_then(|l| serde_json::from_str::<Value>(l).ok())
                        {
                            rho_aut_w60 = last["total"]["W60_x10"].as_u64();
                            rho_aut_iters = last["iterations"].as_u64();
                        }
                    }
                }

                if run_glv_arm(&mut instance, 100, rep, &mut qlog).is_ok() {
                    if let Some(last) = qlog
                        .lines
                        .last()
                        .and_then(|l| serde_json::from_str::<Value>(l).ok())
                    {
                        let gd = last["generic_doublings"].as_u64().unwrap_or(0);
                        let vd = last["glv_doublings"].as_u64().unwrap_or(1);
                        hd2_glv_dbls.push(Some(gd as f64 / vd as f64));
                    }
                } else {
                    hd2_glv_dbls.push(None);
                }

                if let (Ok(nf), Ok(oc), Ok(oi), Ok(tr)) = (nf, oc, oi, tr) {
                    if oc.0.common_logs == oi.0.common_logs && oi.0.common_logs == tr.0.common_logs
                    {
                        fold_agreements += 1;
                    }
                    transport_zero_count += 1;
                    let exp_nf = base_size * base_size;
                    let exp_oi = exp_nf / mechanism.orbit_size();
                    if nf.5 == exp_nf && oi.5 == exp_oi {
                        table_exact_count += 1;
                    }
                    h1_steps.push(Some(nf.1 as f64 / oi.1.max(1) as f64));
                    h1_w60.push(Some(nf.2 as f64 / oi.2.max(1) as f64));
                    h3_la_m.push(Some(nf.3 as f64 / oi.3.max(1) as f64));
                    n1_oc_w60.push(Some(nf.2 as f64 / oc.2.max(1) as f64));
                    e_rho_vs_oi.push(rho_aut_w60.map(|rw| rw as f64 / oi.4.max(1) as f64));
                } else {
                    h1_steps.push(None);
                    h1_w60.push(None);
                    h3_la_m.push(None);
                    n1_oc_w60.push(None);
                    e_rho_vs_oi.push(None);
                }
                hd1_rho_iters.push(match (rho_neg_iters, rho_aut_iters) {
                    (Some(a), Some(b)) if b > 0 => Some(a as f64 / b as f64),
                    _ => None,
                });
            }

            let s_h1 = summarize_paired_ratios("H_1_steps", &h1_steps);
            let s_h1w = summarize_paired_ratios("H_1W", &h1_w60);
            let s_h3 = summarize_paired_ratios("H_3_S2M", &h3_la_m);
            let s_n1 = summarize_paired_ratios("N_1_OC", &n1_oc_w60);
            let s_hd1 = summarize_paired_ratios("H_D1_rho", &hd1_rho_iters);
            let s_hd2 = summarize_paired_ratios("H_D2_glv_dbl", &hd2_glv_dbls);
            let s_e = summarize_paired_ratios("E_rho_over_OI", &e_rho_vs_oi);
            let p_raw = [
                s_h1.p_gt_one,
                s_h1w.p_gt_one,
                s_h3.p_gt_one,
                s_hd1.p_gt_one,
                s_hd2.p_gt_one,
            ];
            let p_holm = holm_bonferroni(&p_raw);
            let (p1, k1, p1w, k1w, p3, k3, prho, krho) = match mechanism {
                Mechanism::A => (3.0, 2.0, 2.7, 2.0, 27.0, 9.0, 3.0_f64.sqrt(), 1.3),
                Mechanism::B => (2.0, 1.4, 1.9, 1.4, 8.0, 4.0, 2.0_f64.sqrt(), 1.15),
            };
            let summary = json!({
                "record": "ladder_rung_summary",
                "protocol": PROTOCOL_LABEL,
                "mechanism": mechanism.context_name(),
                "bits": bits,
                "base_size": base_size,
                "replicates_requested": replicates,
                "replicates_defined": s_h1.n_defined,
                "replicates_censored_or_failed": s_h1.n_censored,
                "fold_agreements": fold_agreements,
                "transport_zero_count": transport_zero_count,
                "table_exact_count": table_exact_count,
                "wall_ms": rung_t0.elapsed().as_millis() as u64,
                "peak_rss_bytes": peak_rss_bytes(),
                "gates": {
                    "H1_steps": {
                        "geom_mean": s_h1.geom_mean, "median": s_h1.median,
                        "sigma_hat": s_h1.sigma_hat,
                        "ci95": [s_h1.t_ci_lo, s_h1.t_ci_hi],
                        "boot95": [s_h1.boot_ci_lo, s_h1.boot_ci_hi],
                        "p_holm": p_holm[0], "verdict": gate_verdict_ge(&s_h1, p1, k1),
                    },
                    "H1W": {
                        "geom_mean": s_h1w.geom_mean, "median": s_h1w.median,
                        "ci95": [s_h1w.t_ci_lo, s_h1w.t_ci_hi],
                        "boot95": [s_h1w.boot_ci_lo, s_h1w.boot_ci_hi],
                        "p_holm": p_holm[1], "verdict": gate_verdict_ge(&s_h1w, p1w, k1w),
                    },
                    "H3_S2M": {
                        "geom_mean": s_h3.geom_mean, "median": s_h3.median,
                        "ci95": [s_h3.t_ci_lo, s_h3.t_ci_hi],
                        "p_holm": p_holm[2], "verdict": gate_verdict_ge(&s_h3, p3, k3),
                    },
                    "N1_NF_over_OC": {
                        "geom_mean": s_n1.geom_mean,
                        "ci95": [s_n1.t_ci_lo, s_n1.t_ci_hi],
                        "verdict": gate_verdict_eq(&s_n1, 1.0),
                    },
                    "HD1_rho_iters": {
                        "geom_mean": s_hd1.geom_mean, "median": s_hd1.median,
                        "ci95": [s_hd1.t_ci_lo, s_hd1.t_ci_hi],
                        "p_holm": p_holm[3], "verdict": gate_verdict_ge(&s_hd1, prho, krho),
                    },
                    "HD2_glv_dbls": {
                        "geom_mean": s_hd2.geom_mean,
                        "ci95": [s_hd2.t_ci_lo, s_hd2.t_ci_hi],
                        "p_holm": p_holm[4],
                    },
                    "E_rho_over_OI": {
                        "geom_mean": s_e.geom_mean, "median": s_e.median,
                        "ci95": [s_e.t_ci_lo, s_e.t_ci_hi],
                        "verdict": gate_verdict_e_rho(&s_e),
                    },
                    "R0_over_NF_W60": if !r0_vs_nf_w60.is_empty() {
                        let sr = summarize_paired_ratios("R0_over_NF", &r0_vs_nf_w60);
                        json!({"geom_mean": sr.geom_mean, "ci95": [sr.t_ci_lo, sr.t_ci_hi], "n": sr.n_defined})
                    } else {
                        Value::Null
                    }
                }
            });
            eprintln!("{}", serde_json::to_string(&summary).unwrap());
        }
    }
    let mut c_curves = Vec::new();
    let mut cur_p = 37_u64;
    while c_curves.len() < 4 {
        if let Ok((p, a, b)) = find_c_curve_with_min_orb(cur_p, 15) {
            c_curves.push((p, a, b));
            cur_p = p + 1;
        } else {
            break;
        }
    }
    let mut c_w_ratios = Vec::new();
    let mut c_rho_ratios = Vec::new();
    let mut c_e_ratios = Vec::new();
    for (idx, &(p, a, b)) in c_curves.iter().enumerate() {
        if let Ok(rec) = run_arm_c_e2e(p, a, b, idx) {
            let raw_w = rec["Raw"]["cold_W60_x10"].as_u64().unwrap_or(0) as f64;
            let orb_w = rec["Orb"]["cold_W60_x10"].as_u64().unwrap_or(1) as f64;
            let r_neg = rec["RHO-neg"]["iterations"].as_u64().unwrap_or(0) as f64;
            let r_pi = rec["RHO-pi"]["iterations"].as_u64().unwrap_or(1) as f64;
            let r_pi_w = rec["RHO-pi"]["W60_x10"].as_u64().unwrap_or(0) as f64;
            c_w_ratios.push(Some(raw_w / orb_w));
            c_rho_ratios.push(Some(r_neg / r_pi));
            c_e_ratios.push(Some(r_pi_w / orb_w));
            eprintln!("{}", serde_json::to_string(&rec).unwrap());
        }
    }
    let sc_w = summarize_paired_ratios("C_Raw_over_Orb_W60", &c_w_ratios);
    let sc_rho = summarize_paired_ratios("C_RHO_neg_over_pi", &c_rho_ratios);
    let sc_e = summarize_paired_ratios("E_C_rho_over_Orb", &c_e_ratios);
    eprintln!(
        "{}",
        serde_json::to_string(&json!({
            "record": "arm_c_ladder_summary",
            "n_curves": sc_w.n_defined,
            "Raw_over_Orb_W60": {"geom_mean": sc_w.geom_mean, "ci95": [sc_w.t_ci_lo, sc_w.t_ci_hi]},
            "RHO_neg_over_pi_iters": {"geom_mean": sc_rho.geom_mean, "ci95": [sc_rho.t_ci_lo, sc_rho.t_ci_hi]},
            "E_C_rho_over_Orb": {"geom_mean": sc_e.geom_mean, "ci95": [sc_e.t_ci_lo, sc_e.t_ci_hi], "verdict": gate_verdict_e_rho(&sc_e)},
            "total_ladder_wall_ms": ladder_start.elapsed().as_millis() as u64,
            "peak_rss_bytes": peak_rss_bytes(),
        }))
        .unwrap()
    );
    Ok(())
}

fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

fn add_mod(a: u64, b: u64, modulus: u64) -> u64 {
    ((a as u128 + b as u128) % modulus as u128) as u64
}

fn sub_mod(a: u64, b: u64, modulus: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        modulus - (b - a)
    }
}

fn mul_mod(a: u64, b: u64, modulus: u64) -> u64 {
    ((a as u128 * b as u128) % modulus as u128) as u64
}

fn mod_pow(mut base: u64, mut exponent: u64, modulus: u64) -> u64 {
    let mut out = 1 % modulus;
    while exponent != 0 {
        if exponent & 1 == 1 {
            out = mul_mod(out, base, modulus);
        }
        base = mul_mod(base, base, modulus);
        exponent >>= 1;
    }
    out
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let result = match args.first().map(String::as_str) {
        Some("toy-a") | Some("toy-b") => {
            let mechanism = if args[0] == "toy-a" {
                Mechanism::A
            } else {
                Mechanism::B
            };
            let size = match args.get(1) {
                Some(value) => value.parse().map_err(|e| format!("invalid size: {e}")),
                None => Ok(if mechanism == Mechanism::A { 6 } else { 4 }),
            };
            let max_steps = match args.get(2) {
                Some(value) => value.parse().map_err(|e| format!("invalid step cap: {e}")),
                None => Ok(4096),
            };
            size.and_then(|size| {
                max_steps.and_then(|steps| run_toy_panel(mechanism, size, steps))
            })
        }
        Some("pilot-a") | Some("pilot-b") => {
            let mechanism = if args[0] == "pilot-a" {
                Mechanism::A
            } else {
                Mechanism::B
            };
            let min_p = match args.get(1) {
                Some(v) => v.parse().map_err(|e| format!("invalid min_p: {e}")),
                None => Ok(1009_u64),
            };
            let size = match args.get(2) {
                Some(v) => v.parse().map_err(|e| format!("invalid size: {e}")),
                None => Ok(if mechanism == Mechanism::A { 18 } else { 16 }),
            };
            min_p.and_then(|min_p| {
                size.and_then(|size| run_pilot_panel(mechanism, min_p, size, 16_384, 200))
            })
        }
        Some("toy-c") => {
            let min_p = args.get(1).and_then(|v| v.parse().ok()).unwrap_or(13_u64);
            let params = if args.len() >= 4 {
                let a = args[2].parse().map_err(|e| format!("invalid a: {e}"));
                let b = args[3].parse().map_err(|e| format!("invalid b: {e}"));
                a.and_then(|a| b.map(|b| (min_p, a, b)))
            } else {
                find_toy_c_curve(min_p)
            };
            params.and_then(|(p, a, b)| run_toy_c_panel(p, a, b)).map(|cert| {
                let mut log = ReplayLog::new();
                log.emit(cert);
                log.finish();
            })
        }
        Some("certify-32bit") => run_certify_32bit(),
        Some("ladder") => {
            let reps = args.get(1).and_then(|v| v.parse().ok()).unwrap_or(12_usize);
            run_ladder(reps)
        }
        Some("arm-c-e2e") => {
            let min_p = args.get(1).and_then(|v| v.parse().ok()).unwrap_or(37_u64);
            find_c_curve_with_min_orb(min_p, 15)
                .and_then(|(p, a, b)| run_arm_c_e2e(p, a, b, 0))
                .map(|cert| {
                    let mut log = ReplayLog::new();
                    log.emit(cert);
                    log.finish();
                })
        }
        Some("verify") => args
            .get(1)
            .ok_or("verify requires a JSONL path".to_string())
            .and_then(|path| {
                std::fs::read_to_string(path)
                    .map_err(|e| e.to_string())
                    .and_then(|text| verify_replay_jsonl(&text))
            })
            .map(|receipt| println!("{}", serde_json::to_string(&receipt).unwrap())),
        Some("gaps") | None => {
            let mut log = ReplayLog::new();
            blocked_gaps(&mut log, None);
            log.finish();
            Ok(())
        }
        Some(other) => Err(format!(
            "unknown command {other}; use toy-a [N] [steps], toy-b [N] [steps], verify PATH, or gaps"
        )),
    };
    if let Err(error) = result {
        eprintln!("BLOCKED: {error}");
        std::process::exit(2);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_base(instance: &mut PublicInstance, size: usize) -> FactorBase {
        let class = match instance.mechanism {
            Mechanism::A => "CA",
            Mechanism::B => "CB",
        };
        let mut stream = public_stream(format!(
            "{}/{class}/0/base/0",
            instance.mechanism.context_name()
        ));
        FactorBase::deterministic_closed(instance, size, &mut stream)
            .expect("test base")
            .0
    }

    #[test]
    fn frozen_stream_is_reproducible_and_counts_actual_bytes() {
        let context = "A/NF/0/inst/0".to_string();
        let mut left = public_stream(context.clone());
        let mut right = public_stream(context);
        for _ in 0..100 {
            assert_eq!(left.below(101), right.below(101));
        }
        assert_eq!(left.bytes_consumed, right.bytes_consumed);
        assert_eq!(left.bytes_consumed % 8, 0);
        assert_ne!(
            left.next_u64(),
            public_stream("A/NF/0/inst/1".into()).next_u64()
        );
    }

    #[test]
    fn exact_a_pair_counts_and_rank_replay() {
        let mut instance = toy_instance(Mechanism::A).unwrap();
        let base = test_base(&mut instance, 6);
        let nf = build_pair_table(&mut instance, &base, Arm::Nf).unwrap();
        let oi = build_pair_table(&mut instance, &base, Arm::Oi).unwrap();
        assert_eq!(nf.entries.len(), 36);
        assert_eq!(oi.entries.len(), 12);
        assert_eq!(nf.entries.len(), 3 * oi.entries.len());
        assert_eq!(oi.unknowns, 2);
        let matrix = vec![vec![1, 1, 4], vec![1, 2, 6], vec![2, 3, 3]];
        let certificate = dense_rank_certificate(&matrix, 2, 7).unwrap();
        assert_eq!(certificate.rank, 2);
        assert_eq!(certificate.reverse_rank, 2);
        verify_rank_certificate(&certificate).unwrap();
    }

    #[test]
    fn exact_b_pair_counts_keep_antipodal_one_unknown_rows() {
        let mut instance = toy_instance(Mechanism::B).unwrap();
        let base = test_base(&mut instance, 4);
        let nf = build_pair_table(&mut instance, &base, Arm::Nf).unwrap();
        let oi = build_pair_table(&mut instance, &base, Arm::Oi).unwrap();
        assert_eq!(nf.entries.len(), 16);
        assert_eq!(oi.entries.len(), 16 / 2);
        assert_ne!(oi.entries.len(), (16 + 4) / 2, "obsolete v1 count");
        assert_eq!(nf.entries.len(), 2 * oi.entries.len());
        assert_eq!(oi.unknowns, 2);
        assert_eq!(oi.fixed_entry_count, 0);
        assert_eq!(oi.one_unknown_pair, 2);
        assert_eq!(oi.one_unknown_doubling, 2);
    }

    #[test]
    fn f7_multimap_key_one_reaches_oi_rank_two() {
        let mut instance = toy_instance(Mechanism::A).unwrap();
        let base = test_base(&mut instance, 6);
        let oi = build_pair_table(&mut instance, &base, Arm::Oi).unwrap();
        let bucket = oi.by_x.get(&1).expect("F7 OI key 1 bucket");
        assert!(bucket.len() > 1, "regression requires a multimap bucket");
        let rows: Vec<_> = bucket
            .iter()
            .map(|&index| {
                let mut row = oi.entries[index].row.clone();
                row.push(0);
                row
            })
            .collect();
        let certificate = dense_rank_certificate(&rows, 2, instance.n).unwrap();
        assert_eq!(certificate.rank, 2);
        assert_eq!(oi.rank_table(instance.n).unwrap(), 2);
        assert_eq!(oi.entries.len(), 12);
        assert_eq!(oi.by_x.len(), 2);
        assert_eq!(oi.one_unknown_pair, 4);
    }

    #[test]
    fn fixed_c_entry_three_probes_emits_once() {
        let probes = 3_u64;
        let reached = reached_entries(&[vec![7], vec![7], vec![7]]);
        assert_eq!(probes, 3);
        assert_eq!(
            reached.len(),
            1,
            "fixed C entry must not be emitted three times"
        );
        assert_eq!(reached_entries(&[vec![7, 9], vec![7], vec![9]]).len(), 2);
    }

    #[test]
    fn f17_canonical_representatives_fold_to_five_two() {
        let mut instance = toy_instance(Mechanism::B).unwrap();
        assert_eq!(instance.curve.field.p, 17);
        assert!(
            !((instance.n as u128) * (instance.n as u128) > 16 * instance.curve.field.p as u128)
        );
        let base = FactorBase {
            points: vec![
                AffinePoint::affine(4, 5),
                AffinePoint::affine(8, 3),
                AffinePoint::affine(9, 12),
                AffinePoint::affine(13, 3),
            ],
        };
        for &point in &base.points {
            assert_eq!(
                instance.curve.scalar_mul(point, instance.n),
                AffinePoint::Infinity
            );
        }
        let mut log = ReplayLog::new();
        let mut results = Vec::new();
        for arm in [Arm::Oc, Arm::Oi, Arm::T] {
            results.push(
                run_arm(
                    &mut instance,
                    base.clone(),
                    arm,
                    json!({"construction": "exhaustive_toy", "toy": true}),
                    &[],
                    0,
                    256,
                    &mut log,
                )
                .unwrap(),
            );
        }
        let oi = results.iter().find(|result| result.arm == Arm::Oi).unwrap();
        let representatives = unknown_representatives(&mut instance, &oi.base).unwrap();
        assert_eq!(
            representatives,
            vec![CoordinateTarget::new(4, 5), CoordinateTarget::new(8, 3)]
        );
        for result in &results {
            assert_eq!(result.common_logs.get(&4), Some(&5));
            assert_eq!(result.common_logs.get(&8), Some(&2));
            assert_ne!(result.common_logs.get(&8), Some(&11));
        }
    }

    #[test]
    fn rank_certificate_detects_deficiency_and_tampering() {
        let matrix = vec![vec![1, 2, 3], vec![2, 4, 6], vec![1, 1, 0]];
        let certificate = dense_rank_certificate(&matrix, 2, 7).unwrap();
        assert_eq!(certificate.rank, 2);
        assert_eq!(certificate.solution, Some(vec![4, 3]));
        let deficient = dense_rank_certificate(&matrix[..2], 2, 7).unwrap();
        assert_eq!(deficient.rank, 1);
        assert_eq!(deficient.solution, None);
        let mut tampered = certificate;
        tampered.rank = 1;
        assert!(verify_rank_certificate(&tampered).is_err());
    }

    #[test]
    fn arbitrary_coordinate_target_verifies_without_discrete_log() {
        let mut instance = toy_instance(Mechanism::A).unwrap();
        let target = instance
            .curve
            .lift_x(instance.generator.x)
            .unwrap()
            .coordinates()
            .unwrap();
        let relation = LinearRelation {
            generator: instance.generator,
            target,
            alpha: 0,
            beta: 1,
            terms: vec![RelationTerm {
                point: instance.generator,
                coefficient: 1,
            }],
        };
        assert!(instance.curve.verify_linear_relation(&relation));
    }

    #[test]
    fn planted_generator_rejects_public_master_and_reveals_after_plant() {
        let mut instance = toy_instance(Mechanism::A).unwrap();
        assert!(SecretPlantedGenerator::new(public_master(), "bad".into()).is_err());
        let secret = [0x42; 32];
        let mut generator = SecretPlantedGenerator::new(secret, "test/planted".into()).unwrap();
        let excluded = BTreeSet::new();
        let mut accepted = BTreeSet::new();
        let commitment = generator
            .plant(&mut instance, 0, &excluded, &mut accepted)
            .unwrap();
        let mut reveal_accepted = BTreeSet::new();
        let reveal = generator
            .reveal(&instance, &commitment, &excluded, &mut reveal_accepted)
            .unwrap();
        assert_eq!(reveal.commitment, commitment.commitment);
        assert_eq!(
            instance
                .curve
                .scalar_mul(AffinePoint::Affine(instance.generator), reveal.scalar)
                .coordinates(),
            Some(commitment.target)
        );
    }

    #[test]
    fn replay_verifier_recomputes_rank_and_root() {
        let certificate = dense_rank_certificate(&[vec![1, 0, 2], vec![0, 1, 3]], 2, 7).unwrap();
        let line = serde_json::to_string(&json!({
            "record": "rank_certificate",
            "protocol": PROTOCOL_LABEL,
            "certificate": certificate,
        }))
        .unwrap();
        let root = replay_chain_root(&[line.clone()]);
        let last = serde_json::to_string(&json!({
            "record": "replay_certificate",
            "format": "sefic-jsonl-v1.3",
            "blake3_root": root,
            "event_count": 1,
        }))
        .unwrap();
        let text = format!("{line}\n{last}\n");
        assert_eq!(verify_replay_jsonl(&text).unwrap()["verified"], true);
        let tampered_line = line.replace("2],[0,1,3]", "3],[0,1,3]");
        assert_ne!(
            tampered_line, line,
            "test must actually tamper with the matrix"
        );
        let tampered_text = format!("{tampered_line}\n{last}\n");
        assert!(verify_replay_jsonl(&tampered_text).is_err());
    }

    #[test]
    fn pilot_a_end_to_end_six_targets_with_rho_and_glv() {
        let mut inst_stream = public_stream("A/shared/0/inst/0".into());
        let mut instance =
            pilot_instance_with_stream(Mechanism::A, 1009, 1521, &mut inst_stream).unwrap();
        let mut base_stream = public_stream("A/CA/0/base/0".into());
        let (base, _) = FactorBase::deterministic_closed(&mut instance, 18, &mut base_stream).unwrap();
        let mut rnd_stream = public_stream("A/Rnd/0/base/0".into());
        let (rnd_base, _) = FactorBase::deterministic(&mut instance, 6, &mut rnd_stream).unwrap();
        let excluded: BTreeSet<u64> = base
            .points
            .iter()
            .chain(rnd_base.points.iter())
            .map(|p| p.coordinates().unwrap().x)
            .chain(std::iter::once(instance.generator.x))
            .collect();
        let mut h_stream = public_stream("A/shared/0/holdout/0".into());
        let (mut holdouts, _rej, feasible) =
            natural_holdouts(&mut instance, 4, &excluded, &mut h_stream).unwrap();
        assert!(feasible, "pilot A must have >= 64 out-of-base G x-classes");
        assert_eq!(holdouts.len(), 4);
        let secret = [0xA7; 32];
        let mut planted = SecretPlantedGenerator::new(secret, "A/shared/0/planted/0".into()).unwrap();
        let mut acc: BTreeSet<u64> = holdouts.iter().map(|h| h.target.x).collect();
        let mut reveal_acc = acc.clone();
        let mut comms = Vec::new();
        for idx in 0..2 {
            let comm = planted.plant(&mut instance, idx, &excluded, &mut acc).unwrap();
            holdouts.push(Holdout {
                kind: "planted".into(),
                target: comm.target,
                commitment: Some(comm.commitment.clone()),
            });
            comms.push(comm);
        }
        assert_eq!(holdouts.len(), 6);

        let mut log = ReplayLog::new();
        let oc = run_arm(&mut instance, base.clone(), Arm::Oc, json!({}), &holdouts, 0, 16_384, &mut log).unwrap();
        let oi = run_arm(&mut instance, base.clone(), Arm::Oi, json!({}), &holdouts, 0, 16_384, &mut log).unwrap();
        let t = run_arm(&mut instance, base.clone(), Arm::T, json!({}), &holdouts, 0, 16_384, &mut log).unwrap();
        assert_eq!(oc.common_logs, oi.common_logs);
        assert_eq!(oi.common_logs, t.common_logs);
        assert_eq!(oi.holdout_scalars.len(), 6);
        assert_eq!(oc.holdout_scalars, oi.holdout_scalars);
        assert_eq!(t.holdout_scalars, oi.holdout_scalars);

        let rho_neg = run_pollard_rho(&mut instance, &holdouts, false, 0, 2, 200_000, &mut log).unwrap();
        let rho_aut = run_pollard_rho(&mut instance, &holdouts, true, 0, 2, 200_000, &mut log).unwrap();
        assert_eq!(rho_neg.len(), 6);
        assert_eq!(rho_neg, oi.holdout_scalars);
        assert_eq!(rho_aut, oi.holdout_scalars);

        run_glv_arm(&mut instance, 64, 0, &mut log).unwrap();

        for comm in &comms {
            let reveal = planted.reveal(&instance, comm, &excluded, &mut reveal_acc).unwrap();
            assert_eq!(oi.holdout_scalars.get(&comm.target), Some(&reveal.scalar));
        }
        let text = log.finish().join("\n");
        let verified = verify_replay_jsonl(&text).unwrap();
        assert_eq!(verified["verified"], true);
    }

    #[test]
    fn pilot_b_end_to_end_six_targets_with_rho_and_glv() {
        let mut inst_stream = public_stream("B/shared/0/inst/0".into());
        let mut instance =
            pilot_instance_with_stream(Mechanism::B, 1009, 1521, &mut inst_stream).unwrap();
        let mut base_stream = public_stream("B/CB/0/base/0".into());
        let (base, _) = FactorBase::deterministic_closed(&mut instance, 16, &mut base_stream).unwrap();
        let mut rnd_stream = public_stream("B/Rnd/0/base/0".into());
        let (rnd_base, _) = FactorBase::deterministic(&mut instance, 8, &mut rnd_stream).unwrap();
        let excluded: BTreeSet<u64> = base
            .points
            .iter()
            .chain(rnd_base.points.iter())
            .map(|p| p.coordinates().unwrap().x)
            .chain(std::iter::once(instance.generator.x))
            .collect();
        let mut h_stream = public_stream("B/shared/0/holdout/0".into());
        let (mut holdouts, _rej, feasible) =
            natural_holdouts(&mut instance, 4, &excluded, &mut h_stream).unwrap();
        assert!(feasible, "pilot B must have >= 64 out-of-base G x-classes");
        let secret = [0xB7; 32];
        let mut planted = SecretPlantedGenerator::new(secret, "B/shared/0/planted/0".into()).unwrap();
        let mut acc: BTreeSet<u64> = holdouts.iter().map(|h| h.target.x).collect();
        let mut reveal_acc = acc.clone();
        let mut comms = Vec::new();
        for idx in 0..2 {
            let comm = planted.plant(&mut instance, idx, &excluded, &mut acc).unwrap();
            holdouts.push(Holdout {
                kind: "planted".into(),
                target: comm.target,
                commitment: Some(comm.commitment.clone()),
            });
            comms.push(comm);
        }

        let mut log = ReplayLog::new();
        let oc = run_arm(&mut instance, base.clone(), Arm::Oc, json!({}), &holdouts, 0, 16_384, &mut log).unwrap();
        let oi = run_arm(&mut instance, base.clone(), Arm::Oi, json!({}), &holdouts, 0, 16_384, &mut log).unwrap();
        let t = run_arm(&mut instance, base.clone(), Arm::T, json!({}), &holdouts, 0, 16_384, &mut log).unwrap();
        assert_eq!(oc.common_logs, oi.common_logs);
        assert_eq!(oi.common_logs, t.common_logs);
        assert_eq!(oi.holdout_scalars.len(), 6);
        assert_eq!(oc.holdout_scalars, oi.holdout_scalars);
        assert_eq!(t.holdout_scalars, oi.holdout_scalars);

        let rho_neg = run_pollard_rho(&mut instance, &holdouts, false, 0, 2, 200_000, &mut log).unwrap();
        let rho_aut = run_pollard_rho(&mut instance, &holdouts, true, 0, 2, 200_000, &mut log).unwrap();
        assert_eq!(rho_neg, oi.holdout_scalars);
        assert_eq!(rho_aut, oi.holdout_scalars);

        run_glv_arm(&mut instance, 64, 0, &mut log).unwrap();

        for comm in &comms {
            let reveal = planted.reveal(&instance, comm, &excluded, &mut reveal_acc).unwrap();
            assert_eq!(oi.holdout_scalars.get(&comm.target), Some(&reveal.scalar));
        }
        let text = log.finish().join("\n");
        let verified = verify_replay_jsonl(&text).unwrap();
        assert_eq!(verified["verified"], true);
    }

    #[test]
    fn toy_c_fp3_burnside_and_fix_rank_zero() {
        let (p, a, b) = find_toy_c_curve(13).unwrap();
        let cert = run_toy_c_panel(p, a, b).unwrap();
        assert_eq!(cert["burnside_exact_ok"], true);
        assert_eq!(cert["W_fix_all_killed_by_N1"], true);
        assert_eq!(cert["W_fix_G_rank"], 0);
        assert_eq!(cert["m3_probe_dedup_verified"], true);
        assert_eq!(cert["gcd_N1_n"], 1);
    }

    #[test]
    fn unavailable_map_negative_controls_refuse_automorphism_arms() {
        // B-null: p = 19 (3 mod 4), y^2 = x^3 + x => i not in F_p
        let b_null = ShortWeierstrass::new(19, 1, 0).unwrap();
        assert!(SpecialEndomorphism::for_curve(&b_null).is_err());
        // A-unavail: p = 17 (2 mod 3), y^2 = x^3 + 3 => zeta not in F_p
        let a_unavail = ShortWeierstrass::new(17, 0, 3).unwrap();
        assert!(SpecialEndomorphism::for_curve(&a_unavail).is_err());
    }

    #[test]
    fn r0_full_point_arm_matches_compatibility_class_and_2n2_entries() {
        let mut inst_stream = public_stream("A/shared/0/inst/0".into());
        let mut instance =
            pilot_instance_with_stream(Mechanism::A, 1009, 1521, &mut inst_stream).unwrap();
        let mut base_stream = public_stream("A/CA/0/base/0".into());
        let (base, _) =
            FactorBase::deterministic_closed(&mut instance, 12, &mut base_stream).unwrap();
        let r0_table = build_pair_table(&mut instance, &base, Arm::R0).unwrap();
        assert_eq!(r0_table.entries.len(), 2 * 12 * 12);
        assert_eq!(r0_table.unknowns, 24);
        let mut log = ReplayLog::new();
        let r0 = run_arm(&mut instance, base.clone(), Arm::R0, json!({}), &[], 0, 16_384, &mut log).unwrap();
        let oi = run_arm(&mut instance, base.clone(), Arm::Oi, json!({}), &[], 0, 16_384, &mut log).unwrap();
        assert_eq!(r0.certificate.rank, 24);
        assert_eq!(r0.common_logs, oi.common_logs);
        let text = log.finish().join("\n");
        assert_eq!(verify_replay_jsonl(&text).unwrap()["verified"], true);
    }

    #[test]
    fn arm_c_e2e_ic_vs_rho_pi_and_fix_rank_zero() {
        let (p, a, b) = find_c_curve_with_min_orb(37, 15).unwrap();
        let cert = run_arm_c_e2e(p, a, b, 0).unwrap();
        assert_eq!(cert["targets_verified"], 4);
        assert_eq!(cert["Fix_rank"], 0);
        assert_eq!(cert["Fix_all_killed_by_N1"], true);
        assert!(cert["Orb"]["cold_W60_x10"].as_u64().unwrap() > 0);
        assert!(cert["RHO-pi"]["W60_x10"].as_u64().unwrap() > 0);
    }

    #[test]
    fn statistical_engine_and_holm_bonferroni_exact() {
        let ratios = vec![Some(2.9), Some(3.1), Some(3.0), Some(2.85), Some(3.15), Some(3.0)];
        let stats = summarize_paired_ratios("test_h1", &ratios);
        assert_eq!(stats.n_defined, 6);
        assert_eq!(stats.n_censored, 0);
        assert!((stats.geom_mean - 3.0).abs() < 0.05);
        assert!(stats.t_ci_lo > 2.8 && stats.t_ci_hi < 3.2);
        assert!(stats.boot_ci_lo > 2.8 && stats.boot_ci_hi < 3.2);
        assert_eq!(gate_verdict_ge(&stats, 3.0, 2.0), "support");
        // Censoring test: >10% censored => inconclusive_censored
        let censored = vec![Some(3.0), None, Some(3.0), Some(3.0)];
        let sc = summarize_paired_ratios("test_cens", &censored);
        assert_eq!(gate_verdict_ge(&sc, 3.0, 2.0), "inconclusive_censored");
        // Holm-Bonferroni step-down check
        let adj = holm_bonferroni(&[0.01, 0.04, 0.03, 0.005]);
        assert!((adj[3] - 0.02).abs() < 1e-12);
        assert!((adj[0] - 0.03).abs() < 1e-12);
        assert!((adj[2] - 0.06).abs() < 1e-12);
        assert!((adj[1] - 0.06).abs() < 1e-12);
    }
}
