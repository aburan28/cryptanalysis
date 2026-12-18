//! Corrected SEF-IC/v1 driver infrastructure and small, deterministic A/B panels.
//!
//! This is an experiment driver, not a benchmark.  It deliberately emits raw
//! operation ledgers instead of a combined W: the review correctly observes
//! that the square-root coefficient (and several other corrected costs) were
//! not frozen.  C/Fp3, rho/GLV, R0, unavailable/null panels, and the complete
//! six-target endpoint are reported BLOCKED rather than silently approximated.
//!
//! Run `toy-a`, `toy-b`, or `verify <jsonl>`.  Toy instances are exhaustive,
//! deterministic public instances and are not claimed to be the frozen 32-bit
//! instances.  A 32-byte secret in SEFIC_PLANTED_SECRET enables two planted
//! targets; the public experiment master is rejected for this purpose.

use cryptanalysis_suite::cryptanalysis::special_endomorphism_ic::{
    is_prime_u64, AffinePoint, CoordinateTarget, EndomorphismEigenvalue, FieldOpCounts,
    GroupOpCounts, LinearRelation, RelationTerm, ShortWeierstrass, SpecialEndomorphism,
};
use rand::{RngCore, SeedableRng};
use rand_chacha::ChaCha20Rng;
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};

const PUBLIC_MASTER_HEX: &str = "7a3e9c1d5b2f8e0a4c6d2b9f1e3a7c5d0b8f6e2a9c4d1b7e3f5a0c8d2e6b4f9a";
const SEED_CONTEXT: &str = "experiment-seeds/v1.2";
const WALK_BRANCHES: usize = 32;
const RESTART_STEPS: usize = 1 << 16;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
enum Mechanism {
    A,
    B,
}

impl Mechanism {
    fn name(self) -> &'static str {
        match self {
            Self::A => "A-j0",
            Self::B => "B-j1728",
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
    Nf,
    Oc,
    Oi,
    T,
    Rnd,
}

impl Arm {
    fn name(self) -> &'static str {
        match self {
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
}

#[derive(Clone)]
struct FrozenStream {
    rng: ChaCha20Rng,
    context: String,
    bytes_consumed: u64,
}

impl FrozenStream {
    fn new(master: &[u8; 32], context: String) -> Self {
        let key = blake3::derive_key(&format!("{SEED_CONTEXT} {context}"), master);
        Self {
            rng: ChaCha20Rng::from_seed(key),
            context,
            bytes_consumed: 0,
        }
    }

    fn next_u64(&mut self) -> u64 {
        self.bytes_consumed += 8;
        self.rng.next_u64()
    }

    fn fill_bytes(&mut self, output: &mut [u8]) {
        self.bytes_consumed += output.len() as u64;
        self.rng.fill_bytes(output);
    }

    fn below(&mut self, bound: u64) -> Option<u64> {
        if bound == 0 {
            return None;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let value = self.next_u64();
            if value >= threshold {
                return Some(value % bound);
            }
        }
    }

    /// Uniform in `1..bound`, used where zero would produce the point at infinity.
    fn nonzero_below(&mut self, bound: u64) -> Option<u64> {
        if bound <= 1 {
            return None;
        }
        self.below(bound - 1).map(|value| value + 1)
    }

    fn receipt(&self) -> Value {
        json!({"context": self.context, "stream_bytes": self.bytes_consumed})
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
    ) -> Result<PlantedCommitment, String> {
        let scalar = self
            .plant_stream
            .nonzero_below(instance.n)
            .ok_or("subgroup order has no nonzero scalar")?;
        let target = instance
            .curve
            .scalar_mul(AffinePoint::Affine(instance.generator), scalar)
            .coordinates()
            .ok_or("planted target is infinity; regenerate with another secret")?;
        let mut blinding = [0_u8; 32];
        self.plant_stream.fill_bytes(&mut blinding);
        let mut committed = Vec::with_capacity(40);
        committed.extend_from_slice(&scalar.to_le_bytes());
        committed.extend_from_slice(&blinding);
        let commitment = blake3::hash(&committed).to_hex().to_string();
        let _ = index; // Sequential positions in one withheld stream are distinct.
        Ok(PlantedCommitment { target, commitment })
    }

    fn reveal(
        &mut self,
        instance: &PublicInstance,
        commitment: &PlantedCommitment,
    ) -> Result<PlantedReveal, String> {
        // This driver reveals by regenerating the secret stream only after the
        // output freeze.  A production runner should persist the sealed secret
        // envelope; no secret value is ever placed in the solver input.
        let scalar = self
            .reveal_stream
            .nonzero_below(instance.n)
            .ok_or("subgroup order has no nonzero scalar")?;
        let mut blinding = [0_u8; 32];
        self.reveal_stream.fill_bytes(&mut blinding);
        let mut committed = Vec::with_capacity(40);
        committed.extend_from_slice(&scalar.to_le_bytes());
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
        json!({
            "mechanism": self.mechanism.name(),
            "p": self.curve.field.p,
            "a": self.curve.a,
            "b": self.curve.b,
            "subgroup_order": self.n,
            "cofactor": self.h,
            "generator": coordinate_json(self.generator),
            "lambda": self.eigenvalue.lambda,
            "generator_order_certified": true,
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
    let mut stream = public_stream(format!("{}/shared/0/inst/0", mechanism.name()));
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
            if mechanism == Mechanism::B {
                let mut field = curve.field.clone();
                let minus_a = field.sub(0, a);
                if field.sqrt(minus_a).is_some() {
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
            for canonical in accepted {
                seen.insert(canonical.coordinates().expect("affine").x);
                points.push(canonical);
            }
            if points.len() == size {
                points.sort_by_key(|point| point.coordinates().expect("affine").x);
                return Ok((Self { points }, json!({"rejected_candidates": rejected})));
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
}

#[derive(Clone, Debug)]
struct PairTable {
    entries: Vec<PairEntry>,
    by_x: BTreeMap<u64, Vec<usize>>,
    unknowns: usize,
    expected_entries: usize,
    duplicates_removed: usize,
    fixed_entry_count: usize,
    antipodal_orbit_count: usize,
    antipodal_one_unknown_rows: usize,
}

fn nf_entries(curve: &mut ShortWeierstrass, base: &FactorBase) -> Vec<PairEntry> {
    let mut entries = Vec::with_capacity(base.len() * base.len());
    for (i, &left) in base.points.iter().enumerate() {
        let doubled = curve.double(left);
        entries.push(PairEntry {
            output: doubled,
            raw_terms: vec![(left, 2)],
            row: Vec::new(),
        });
        for &right in &base.points[i + 1..] {
            let sum = curve.add(left, right);
            entries.push(PairEntry {
                output: sum,
                raw_terms: vec![(left, 1), (right, 1)],
                row: Vec::new(),
            });
            let negative_right = curve.neg(right);
            let difference = curve.add(left, negative_right);
            entries.push(PairEntry {
                output: difference,
                raw_terms: vec![(left, 1), (right, -1)],
                row: Vec::new(),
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
        let rep_point = orbit
            .iter()
            .find(|p| p.coordinates().expect("affine").x == rep_x)
            .copied()
            .expect("representative");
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
        let entry = if folded {
            canonical_pair_entry(
                &mut instance.curve,
                instance.endomorphism,
                entry,
                instance.mechanism.orbit_size(),
            )
        } else {
            entry
        };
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
        if unique.insert(key.clone(), entry).is_some() {
            duplicates_removed += 1;
        } else if antipodal_class_pair {
            if row_support != 1 {
                return Err("antipodal B entry is not a one-unknown row".into());
            }
            antipodal_orbits.insert(key.0);
            antipodal_one_unknown_rows += 1;
        }
    }
    let entries: Vec<_> = unique.into_values().collect();
    if entries.len() != expected_entries {
        return Err(format!(
            "pair count mismatch: got {}, expected {expected_entries}",
            entries.len()
        ));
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
        if let Some(c) = entry.output.coordinates() {
            by_x.entry(c.x).or_default().push(index);
        }
    }
    Ok(PairTable {
        entries,
        by_x,
        unknowns,
        expected_entries,
        duplicates_removed,
        fixed_entry_count,
        antipodal_orbit_count: antipodal_orbits.len(),
        antipodal_one_unknown_rows,
    })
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
    probes: usize,
}

fn table_hit(
    instance: &mut PublicInstance,
    table: &PairTable,
    arm: Arm,
    current: AffinePoint,
    target: AffinePoint,
    alpha: u64,
    beta: u64,
) -> Result<Option<RelationHit>, String> {
    let q = if arm.folded() {
        instance.mechanism.orbit_size()
    } else {
        1
    };
    let lambda_inverse = mod_pow(instance.eigenvalue.lambda, instance.n - 2, instance.n);
    for probe in 0..q {
        let probed = apply_power(&mut instance.curve, instance.endomorphism, current, probe);
        let Some(c) = probed.coordinates() else {
            continue;
        };
        let Some(candidates) = table.by_x.get(&c.x) else {
            continue;
        };
        for &entry_index in candidates {
            let entry = &table.entries[entry_index];
            for power in 0..q {
                let image = apply_power(&mut instance.curve, instance.endomorphism, probed, power);
                for sign in [1_i64, -1_i64] {
                    let signed = if sign == 1 {
                        image
                    } else {
                        instance.curve.neg(image)
                    };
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
                    // B's x-orbit has size two, but iota has full-point order
                    // four: iota^-1 = -iota.  The folded scalar law already
                    // uses mu^-1 = -mu; geometric recovery needs the same sign.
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
                    return Ok(Some(RelationHit {
                        matrix_row,
                        geometric,
                        probes: q,
                    }));
                }
            }
        }
    }
    Ok(None)
}

fn walk_to_table(
    instance: &mut PublicInstance,
    table: &PairTable,
    arm: Arm,
    target: AffinePoint,
    beta: u64,
    stream: &mut FrozenStream,
    max_steps: usize,
) -> Result<(Option<RelationHit>, Value), String> {
    let g = AffinePoint::Affine(instance.generator);
    let mut transition_scalars = [0_u64; WALK_BRANCHES];
    let mut transitions = [AffinePoint::Infinity; WALK_BRANCHES];
    for (scalar, point) in transition_scalars.iter_mut().zip(transitions.iter_mut()) {
        *scalar = stream.below(instance.n).ok_or("zero subgroup order")?;
        *point = instance.curve.scalar_mul(g, *scalar);
    }
    let mut steps = 0_usize;
    let mut restarts = 0_u64;
    let mut probes = 0_u64;
    while steps < max_steps {
        let mut alpha = stream.below(instance.n).ok_or("zero subgroup order")?;
        let alpha_g = instance.curve.scalar_mul(g, alpha);
        let beta_target = if beta == 0 {
            AffinePoint::Infinity
        } else {
            instance.curve.scalar_mul(target, beta)
        };
        let mut current = instance.curve.add(alpha_g, beta_target);
        for _ in 0..RESTART_STEPS {
            if steps == max_steps {
                break;
            }
            steps += 1;
            if let Some(mut hit) = table_hit(instance, table, arm, current, target, alpha, beta)? {
                probes += hit.probes as u64;
                hit.geometric.target = target.coordinates().unwrap_or(instance.generator);
                return Ok((
                    Some(hit),
                    json!({"steps": steps, "restarts": restarts, "probes": probes}),
                ));
            }
            probes += if arm.folded() {
                instance.mechanism.orbit_size() as u64
            } else {
                1
            };
            let Some(c) = current.coordinates() else {
                break;
            };
            let index = c.x as usize % WALK_BRANCHES;
            current = instance.curve.add(current, transitions[index]);
            alpha = add_mod(alpha, transition_scalars[index], instance.n);
        }
        restarts += 1;
    }
    Ok((
        None,
        json!({"steps": steps, "restarts": restarts, "probes": probes}),
    ))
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
    stream: &mut FrozenStream,
) -> Result<(Vec<Holdout>, u64), String> {
    let mut out = Vec::new();
    let mut rejections = 0;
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
            rejections += 1;
            continue;
        };
        let target = instance.curve.scalar_mul(point, instance.h);
        let Some(target) = target.coordinates() else {
            rejections += 1;
            continue;
        };
        out.push(Holdout {
            kind: "natural".into(),
            target,
            commitment: None,
        });
    }
    Ok((out, rejections))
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

fn counter_json(delta: CounterDelta) -> Value {
    json!({
        "M": delta.field.multiplications,
        "S": delta.field.squarings,
        "I": delta.field.inversions,
        "A": delta.field.linear(),
        "additions": delta.field.additions,
        "subtractions": delta.field.subtractions,
        "negations": delta.field.negations,
        "square_roots": delta.field.square_roots,
        "group": {
            "additions": delta.group.additions,
            "doublings": delta.group.doublings,
            "negations": delta.group.negations,
            "scalar_multiplications": delta.group.scalar_multiplications,
            "endomorphism_evaluations": delta.group.endomorphism_evaluations,
        },
        "combined_W": Value::Null,
        "W_status": "BLOCKED: corrected square-root coefficient not frozen"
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
    holdouts: &[Holdout],
    replicate: usize,
    max_steps: usize,
    log: &mut ReplayLog,
) -> Result<ArmResult, String> {
    let setup_start = snapshot(instance);
    let table = build_pair_table(instance, &base, arm)?;
    log.emit(json!({
        "record": "pair_table_certificate",
        "mechanism": instance.mechanism,
        "arm": arm.name(),
        "base_x_classes": base.len(),
        "unknowns": table.unknowns,
        "entries": table.entries.len(),
        "expected_entries": table.expected_entries,
        "duplicates_removed": table.duplicates_removed,
        "fixed_entry_count_f_B": table.fixed_entry_count,
        "antipodal_orbits": table.antipodal_orbit_count,
        "antipodal_one_unknown_rows": table.antipodal_one_unknown_rows,
        "memory_bytes": pair_table_memory_bytes(&table),
        "memory_accounting": "allocated table payload/index; peak RSS not measured",
        "exact_count_ok": table.entries.len() == table.expected_entries,
        "S0": counter_json(delta_since(instance, setup_start)),
    }));

    let relation_start = snapshot(instance);
    let mut stream = public_stream(format!(
        "{}/{}/0/walk/{replicate}",
        instance.mechanism.name(),
        arm.name()
    ));
    let mut matrix = Vec::<Vec<u64>>::new();
    let mut row_hashes = BTreeSet::new();
    let mut transported_hashes = BTreeSet::new();
    let mut duplicates = 0_u64;
    let mut relation_receipts = Vec::new();
    let mut verification_receipts = Vec::new();
    let relation_cap = table.unknowns.saturating_mul(4).saturating_add(16);
    for _ in 0..relation_cap {
        let (hit, receipt) = walk_to_table(
            instance,
            &table,
            arm,
            AffinePoint::Affine(instance.generator),
            0,
            &mut stream,
            max_steps,
        )?;
        relation_receipts.push(receipt);
        let Some(hit) = hit else {
            continue;
        };
        let verification_start = snapshot(instance);
        let verified = instance.curve.verify_linear_relation(&hit.geometric);
        verification_receipts.push(counter_json(delta_since(instance, verification_start)));
        instance.curve.field.counts = verification_start.0;
        instance.curve.group_counts = verification_start.1;
        if !verified {
            return Err("independent point verification rejected a relation".into());
        }
        let mut row = hit.matrix_row;
        row.push(hit.geometric.alpha);
        let transport = match (arm, instance.mechanism) {
            (Arm::T, Mechanism::A) => Some(sub_mod(1, instance.eigenvalue.lambda, instance.n)),
            (Arm::T, Mechanism::B) => Some(add_mod(1, instance.eigenvalue.lambda, instance.n)),
            _ => None,
        };
        let mut new_rows = vec![row.clone()];
        if let Some(multiplier) = transport {
            new_rows.push(
                row.iter()
                    .map(|&value| mul_mod(value, multiplier, instance.n))
                    .collect(),
            );
        }
        for (row_index, transported_row) in new_rows.into_iter().enumerate() {
            let hash = matrix_digest(&[transported_row.clone()]);
            if !row_hashes.insert(hash.clone()) {
                duplicates += 1;
                continue;
            }
            if row_index == 1 {
                transported_hashes.insert(hash);
            }
            matrix.push(transported_row);
        }
        if matrix.len() >= table.unknowns {
            let certificate = dense_rank_certificate(&matrix, table.unknowns, instance.n)?;
            if certificate.rank == table.unknowns {
                let logs = certificate.solution.clone().expect("full-rank solution");
                let transport_rank_increment = if arm == Arm::T {
                    let untransported: Vec<_> = matrix
                        .iter()
                        .filter(|row| {
                            !transported_hashes.contains(&matrix_digest(&[(*row).clone()]))
                        })
                        .cloned()
                        .collect();
                    let before =
                        dense_rank_certificate(&untransported, table.unknowns, instance.n)?.rank;
                    Some(certificate.rank - before)
                } else {
                    None
                };
                let log_verification = verify_base_logs(instance, &base, arm, &logs)?;
                if log_verification["all_logs_verified"] != true {
                    return Err("independent base-log verification failed".into());
                }
                let common_logs = quotient_logs(instance, &base, arm, &logs)?;
                log.emit(json!({
                    "record": "rank_certificate",
                    "mechanism": instance.mechanism,
                    "arm": arm.name(),
                    "certificate": certificate,
                    "S2": {
                        "M": certificate.counts.multiplications,
                        "S": 0,
                        "I": certificate.counts.inversions,
                        "A": certificate.counts.additions,
                        "square_roots": 0,
                        "pivot_order_replayed_in_reverse": true,
                    },
                    "base_log_verification": log_verification,
                    "transport_rank_increment": transport_rank_increment,
                    "duplicate_rows": duplicates,
                    "relation_hashes": row_hashes,
                    "S1": counter_json(delta_since(instance, relation_start)),
                    "walks": relation_receipts,
                    "relation_verification": verification_receipts,
                    "stream": stream.receipt(),
                }));
                let holdout_scalars = descend_holdouts(
                    instance, &table, arm, &logs, holdouts, replicate, max_steps, log,
                )?;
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
    log.emit(json!({
        "record": "blocked",
        "arm": arm.name(),
        "reason": "rank-deficient at deterministic relation cap",
        "rows": matrix.len(),
        "unknowns": table.unknowns,
        "S1": counter_json(delta_since(instance, relation_start)),
        "stream": stream.receipt(),
    }));
    Err(format!("{} did not reach full native rank", arm.name()))
}

fn verify_base_logs(
    instance: &mut PublicInstance,
    base: &FactorBase,
    arm: Arm,
    logs: &[u64],
) -> Result<Value, String> {
    let start = snapshot(instance);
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
    let verification = counter_json(delta_since(instance, start));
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
    replicate: usize,
    max_steps: usize,
    log: &mut ReplayLog,
) -> Result<BTreeMap<CoordinateTarget, u64>, String> {
    let start = snapshot(instance);
    let mut stream = public_stream(format!(
        "{}/{}/0/holdout/{replicate}",
        instance.mechanism.name(),
        arm.name()
    ));
    let mut solved = BTreeMap::new();
    let mut checks = Vec::new();
    let mut verification_receipts = Vec::new();
    for holdout in holdouts {
        let target = AffinePoint::Affine(holdout.target);
        let (hit, receipt) =
            walk_to_table(instance, table, arm, target, 1, &mut stream, max_steps)?;
        let Some(hit) = hit else {
            checks.push(json!({"target": coordinate_json(holdout.target), "verified": false, "walk": receipt}));
            continue;
        };
        let verification_start = snapshot(instance);
        let relation_verified = instance.curve.verify_linear_relation(&hit.geometric);
        verification_receipts.push(counter_json(delta_since(instance, verification_start)));
        instance.curve.field.counts = verification_start.0;
        instance.curve.group_counts = verification_start.1;
        if !relation_verified {
            return Err("descent relation failed independent point verification".into());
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
            "walk": receipt,
            "target_scalar_not_used_by_solver": true,
        }));
    }
    log.emit(json!({
        "record": "descent_certificate",
        "arm": arm.name(),
        "checks": checks,
        "relation_verification": verification_receipts,
        "S3": counter_json(delta_since(instance, start)),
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

    fn emit(&mut self, value: Value) {
        let line = serde_json::to_string(&value).expect("JSON serialization");
        println!("{line}");
        self.lines.push(line);
    }

    fn root(&self) -> String {
        let mut bytes = Vec::new();
        for line in &self.lines {
            bytes.extend_from_slice(line.as_bytes());
            bytes.push(b'\n');
        }
        blake3::hash(&bytes).to_hex().to_string()
    }

    fn finish(mut self) {
        let root = self.root();
        let event_count = self.lines.len();
        self.emit(json!({
            "record": "replay_certificate",
            "format": "sefic-jsonl-v1",
            "blake3_root": root,
            "event_count": event_count,
        }));
    }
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
    let mut bytes = Vec::new();
    let mut pair_count = 0_usize;
    let mut rank_count = 0_usize;
    for line in &lines[..lines.len() - 1] {
        bytes.extend_from_slice(line.as_bytes());
        bytes.push(b'\n');
        let value: Value = serde_json::from_str(line).map_err(|e| e.to_string())?;
        match value["record"].as_str() {
            Some("pair_table_certificate") => {
                let mechanism: Mechanism = serde_json::from_value(value["mechanism"].clone())
                    .map_err(|e| e.to_string())?;
                let n = value["base_x_classes"]
                    .as_u64()
                    .ok_or("missing pair base size")? as usize;
                let folded = matches!(value["arm"].as_str(), Some("OI" | "T"));
                let expected = expected_pair_count(mechanism, n, folded);
                let expected_unknowns = if folded {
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
                if mechanism == Mechanism::B {
                    if value["fixed_entry_count_f_B"].as_u64() != Some(0) {
                        return Err("B replay has a fixed diagonal entry".into());
                    }
                    if folded
                        && (value["antipodal_orbits"].as_u64() != Some((n / 2) as u64)
                            || value["antipodal_one_unknown_rows"].as_u64() != Some((n / 2) as u64))
                    {
                        return Err("B replay lost antipodal one-unknown rows".into());
                    }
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
    let actual = blake3::hash(&bytes).to_hex().to_string();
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
        "complete E*: four natural plus two planted targets must all verify; missing planted secrets are never substituted with public-master scalars",
        "combined W: corrected square-root weight and full static op-count schedule are not frozen",
        "peak memory and wall time: BLOCKED; only deterministic table payload bytes are certified by this non-benchmark driver",
        "R0: draft's 2N full-point unknowns and 2N^2 raw entries need an exact enumeration convention",
        "rho/GLV: BLOCKED; no implementation in this driver",
        "Frozen 32-bit A/B instance generation: BLOCKED; exhaustive toy search is not the Cornacchia/twist protocol",
        "A-generic and unavailable/null panels: BLOCKED pending certified same-size subgroup construction",
        "statistical gates: pilot CIs, corrected power, censoring, and endpoint thresholds not executed",
        "full replay: verifier recomputes pair counts, ranks and BLAKE3 root; geometric row replay is BLOCKED pending serialized raw relations",
    ];
    for reason in common {
        log.emit(json!({"record":"blocked", "mechanism": mechanism, "reason": reason}));
    }
    log.emit(json!({
        "record": "blocked",
        "mechanism": "C-Fp3",
        "reason": "BLOCKED: no cubic-extension curve arithmetic; fixed x classes must be excluded or Burnside-counted"
    }));
}

fn run_toy_panel(mechanism: Mechanism, size: usize, max_steps: usize) -> Result<(), String> {
    if size == 0 || size % mechanism.orbit_size() != 0 {
        return Err("size must be nonzero and divisible by the x-orbit size".into());
    }
    let mut log = ReplayLog::new();
    log.emit(json!({
        "record": "manifest",
        "protocol": "SEF-IC/v1 corrected-driver; binding prompts/PROTOCOL.md requirements",
        "seed_manifest": SEED_CONTEXT,
        "public_master": PUBLIC_MASTER_HEX,
        "cipher": "BLAKE3 derive_key + ChaCha20 nonce=0 counter=0 via rand_chacha",
        "toy_not_frozen_32_bit_instance": true,
    }));
    let mut instance_stream = public_stream(format!("{}/shared/0/inst/0", mechanism.name()));
    let mut instance = toy_instance_with_stream(mechanism, &mut instance_stream)?;
    log.emit(json!({
        "record":"public_instance",
        "instance": instance.receipt(),
        "stream": instance_stream.receipt(),
        "order_certification": "exhaustive toy point count plus prime-order generator check",
    }));

    let mut base_stream = public_stream(format!("{}/shared/0/base/0", mechanism.name()));
    let base_start = snapshot(&instance);
    let (base, base_receipt) =
        FactorBase::deterministic_closed(&mut instance, size, &mut base_stream)?;
    let base_counters = counter_json(delta_since(&instance, base_start));
    log.emit(json!({
        "record": "base_certificate",
        "base": base.points.iter().map(|&point| point_json(point)).collect::<Vec<_>>(),
        "construction": base_receipt,
        "shared_setup": base_counters,
        "stream": base_stream.receipt(),
    }));
    let mut holdout_stream = public_stream(format!("{}/shared/0/holdout/0", mechanism.name()));
    let (mut holdouts, rejections) = natural_holdouts(&mut instance, 4, &mut holdout_stream)?;

    let mut planted = match std::env::var("SEFIC_PLANTED_SECRET") {
        Ok(secret) => Some(SecretPlantedGenerator::new(
            decode_32(&secret)?,
            format!("{}/shared/0/planted/0", mechanism.name()),
        )?),
        Err(_) => None,
    };
    let mut commitments = Vec::new();
    if let Some(generator) = &mut planted {
        for index in 0..2 {
            let commitment = generator.plant(&mut instance, index)?;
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
        "stream": holdout_stream.receipt(),
        "planted_secret_withheld": planted.is_some(),
        "planted_stream": planted.as_ref().map(|generator| generator.plant_stream.receipt()),
    }));

    let mut results = Vec::new();
    let random_size = size / mechanism.orbit_size();
    for arm in [Arm::Nf, Arm::Oc, Arm::Oi, Arm::T, Arm::Rnd] {
        let arm_base = if arm == Arm::Rnd {
            let mut stream = public_stream(format!("{}/Rnd/0/base/0", mechanism.name()));
            FactorBase::deterministic(&mut instance, random_size, &mut stream)?.0
        } else {
            base.clone()
        };
        match run_arm(
            &mut instance,
            arm_base,
            arm,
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
        .filter(|result| result.arm != Arm::Rnd)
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
            let reveal = generator.reveal(&instance, commitment)?;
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
        let mut stream = public_stream(format!("{}/test/0/base/0", instance.mechanism.name()));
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
        assert_eq!(oi.antipodal_orbit_count, 2);
        assert_eq!(oi.antipodal_one_unknown_rows, 2);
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
        let commitment = generator.plant(&mut instance, 0).unwrap();
        let reveal = generator.reveal(&instance, &commitment).unwrap();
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
            "certificate": certificate,
        }))
        .unwrap();
        let root = blake3::hash(format!("{line}\n").as_bytes())
            .to_hex()
            .to_string();
        let last = serde_json::to_string(&json!({
            "record": "replay_certificate",
            "format": "sefic-jsonl-v1",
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
}
