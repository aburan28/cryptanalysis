//! Exact translation-by-G compression controls on a coordinate delta basis.
//!
//! The public evaluator accepts only E, G, Q coordinates and the subgroup
//! order. Fixture scalars are used to construct Q and to compare outcomes,
//! never by the action certificate or extractor. Dense materialization and
//! cyclic spectral diagonalization are charged controls, not solver claims.

use std::cmp::Ordering;
use std::collections::HashMap;
use std::fs::OpenOptions;
use std::io::Write;
use std::path::{Path, PathBuf};

use clap::Args;
use serde::Deserialize;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

use super::bsgs_fast::FastField;
use super::coordinate_search::{Curve, Gf, Pt, Rng64};

#[derive(Clone, Debug)]
pub struct PublicInstance {
    pub curve: Curve,
    pub generator: Pt,
    pub target: Pt,
    pub subgroup_order: u64,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Work {
    pub basis_evaluations: u64,
    pub group_additions: u64,
    pub scalar_multiplication_group_operations: u64,
    pub coordinate_lookups: u64,
    pub binary_search_comparisons: u64,
    pub field_operations: u64,
    pub dense_table_writes: u64,
    pub hash_table_writes: u64,
    pub hash_table_lookups: u64,
}

impl Work {
    pub fn total(&self) -> u64 {
        self.basis_evaluations
            + self.group_additions
            + self.scalar_multiplication_group_operations
            + self.coordinate_lookups
            + self.binary_search_comparisons
            + self.field_operations
            + self.dense_table_writes
            + self.hash_table_writes
            + self.hash_table_lookups
    }

    fn accumulate(&mut self, other: &Work) {
        self.basis_evaluations += other.basis_evaluations;
        self.group_additions += other.group_additions;
        self.scalar_multiplication_group_operations += other.scalar_multiplication_group_operations;
        self.coordinate_lookups += other.coordinate_lookups;
        self.binary_search_comparisons += other.binary_search_comparisons;
        self.field_operations += other.field_operations;
        self.dense_table_writes += other.dense_table_writes;
        self.hash_table_writes += other.hash_table_writes;
        self.hash_table_lookups += other.hash_table_lookups;
    }

    fn json(&self) -> Value {
        json!({
            "basis_evaluations": self.basis_evaluations,
            "group_additions": self.group_additions,
            "scalar_multiplication_group_operations": self.scalar_multiplication_group_operations,
            "coordinate_lookups": self.coordinate_lookups,
            "binary_search_comparisons": self.binary_search_comparisons,
            "field_operations": self.field_operations,
            "dense_table_writes": self.dense_table_writes,
            "hash_table_writes": self.hash_table_writes,
            "hash_table_lookups": self.hash_table_lookups,
            "charged_total": self.total(),
        })
    }
}

#[derive(Clone, Debug)]
struct CoordinateBasis {
    points: Vec<Pt>,
}

impl CoordinateBasis {
    fn build(curve: &Curve) -> (Self, Work) {
        let mut points = Vec::with_capacity(curve.f.q as usize * 2 + 1);
        points.push(Pt::Inf);
        points.extend(curve.affine_points());
        let basis_evaluations = points_len_as_work(&points);
        let mut work = Work {
            basis_evaluations,
            field_operations: curve.f.q + primality_trial_work(curve.f.q),
            ..Work::default()
        };
        points.sort_by(|a, b| {
            work.binary_search_comparisons += 1;
            compare_points(*a, *b)
        });
        (Self { points }, work)
    }

    fn locate(&self, point: Pt, work: &mut Work) -> Option<usize> {
        work.coordinate_lookups += 1;
        let mut low = 0usize;
        let mut high = self.points.len();
        while low < high {
            work.binary_search_comparisons += 1;
            let mid = low + (high - low) / 2;
            match compare_points(self.points[mid], point) {
                Ordering::Less => low = mid + 1,
                Ordering::Greater => high = mid,
                Ordering::Equal => return Some(mid),
            }
        }
        None
    }
}

fn points_len_as_work(points: &[Pt]) -> u64 {
    points.len() as u64
}

fn compare_points(a: Pt, b: Pt) -> Ordering {
    match (a, b) {
        (Pt::Inf, Pt::Inf) => Ordering::Equal,
        (Pt::Inf, Pt::Aff(..)) => Ordering::Less,
        (Pt::Aff(..), Pt::Inf) => Ordering::Greater,
        (Pt::Aff(ax, ay), Pt::Aff(bx, by)) => (ax, ay).cmp(&(bx, by)),
    }
}

fn scalar_multiplication_work(k: u64) -> u64 {
    if k == 0 {
        0
    } else {
        u64::from(k.count_ones()) + (63 - k.leading_zeros()) as u64
    }
}

fn field_power_work(exponent: u64) -> u64 {
    if exponent == 0 {
        0
    } else {
        u64::from(exponent.count_ones()) + (64 - exponent.leading_zeros()) as u64
    }
}

fn integer_sqrt_floor(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1) as u128 * (x + 1) as u128 <= n as u128 {
        x += 1;
    }
    while x as u128 * x as u128 > n as u128 {
        x -= 1;
    }
    x
}

fn integer_sqrt_ceil(n: u64) -> u64 {
    let floor = integer_sqrt_floor(n);
    if floor * floor == n {
        floor
    } else {
        floor + 1
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = 3u64;
    while d as u128 * d as u128 <= n as u128 {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 2;
    }
    true
}

fn primality_trial_work(n: u64) -> u64 {
    if n < 2 {
        return 0;
    }
    if n.is_multiple_of(2) {
        return 1;
    }
    let mut trials = 1u64;
    let mut d = 3u64;
    while d as u128 * d as u128 <= n as u128 {
        trials += 1;
        if n.is_multiple_of(d) {
            break;
        }
        d += 2;
    }
    trials
}

#[derive(Clone, Debug)]
struct ActionCertificate {
    basis: CoordinateBasis,
    images: Vec<usize>,
    orbit_indices: Vec<usize>,
    work: Work,
}

fn certify_translation(instance: &PublicInstance) -> Result<ActionCertificate, String> {
    let r = instance.subgroup_order;
    if r < 5 || !is_prime(r) {
        return Err("subgroup order must be a prime at least 5".into());
    }
    if instance.generator == Pt::Inf || instance.target == Pt::Inf {
        return Err("generator and target must be nonzero affine points".into());
    }
    let (basis, mut work) = CoordinateBasis::build(&instance.curve);
    work.field_operations += primality_trial_work(r);
    if basis.points.len() != r as usize {
        return Err(format!(
            "prime-order toy requires #E=r: found {} points, declared {r}",
            basis.points.len()
        ));
    }
    if basis.locate(instance.generator, &mut work).is_none()
        || basis.locate(instance.target, &mut work).is_none()
    {
        return Err("generator or target is not on the supplied curve".into());
    }
    if instance.curve.mul(instance.generator, r) != Pt::Inf {
        return Err("[r]G is not infinity".into());
    }
    work.scalar_multiplication_group_operations += scalar_multiplication_work(r);

    let mut images = Vec::with_capacity(r as usize);
    for &point in &basis.points {
        let image = instance.curve.add(point, instance.generator);
        work.group_additions += 1;
        let Some(index) = basis.locate(image, &mut work) else {
            return Err("translation image left the coordinate basis".into());
        };
        images.push(index);
    }
    let mut seen = vec![false; r as usize];
    for &image in &images {
        work.hash_table_lookups += 1;
        if seen[image] {
            return Err("translation is not a permutation".into());
        }
        seen[image] = true;
        work.hash_table_writes += 1;
    }

    let mut orbit_position = HashMap::with_capacity(r as usize);
    let mut current = Pt::Inf;
    for i in 0..r {
        work.hash_table_lookups += 1;
        if orbit_position.insert(current, i as usize).is_some() {
            return Err(format!("orbit repeated before r at {i}"));
        }
        work.hash_table_writes += 1;
        current = instance.curve.add(current, instance.generator);
        work.group_additions += 1;
    }
    if current != Pt::Inf || orbit_position.len() != r as usize {
        return Err("G does not generate the declared coordinate basis".into());
    }

    let mut orbit_indices = Vec::with_capacity(r as usize);
    for (i, &point) in basis.points.iter().enumerate() {
        work.hash_table_lookups += 1;
        let Some(&orbit) = orbit_position.get(&point) else {
            return Err("coordinate point is absent from the G-orbit".into());
        };
        if instance.curve.mul(instance.generator, orbit as u64) != point {
            return Err(format!(
                "scalar-multiplication cross-check failed at basis index {i}"
            ));
        }
        work.scalar_multiplication_group_operations += scalar_multiplication_work(orbit as u64);
        let replay_image = instance.curve.add(point, instance.generator);
        let Some(replay_index) = basis.locate(replay_image, &mut work) else {
            return Err(format!("translation replay left the basis at index {i}"));
        };
        if images[i] != replay_index {
            return Err(format!("translation replay failed at basis index {i}"));
        }
        work.group_additions += 1;
        work.hash_table_lookups += 1;
        if (orbit + 1) % r as usize != orbit_position[&basis.points[images[i]]] {
            return Err(format!("orbit/action mismatch at basis index {i}"));
        }
        orbit_indices.push(orbit);
    }
    Ok(ActionCertificate {
        basis,
        images,
        orbit_indices,
        work,
    })
}

fn extract_target_with_supplied_permutation(
    instance: &PublicInstance,
    action: &ActionCertificate,
    supplied: &[usize],
) -> Result<Value, String> {
    if supplied.len() != action.basis.points.len() {
        return Err("supplied permutation has the wrong basis dimension".into());
    }
    let mut work = Work::default();
    for (i, &point) in action.basis.points.iter().enumerate() {
        let expected_point = instance.curve.add(point, instance.generator);
        work.group_additions += 1;
        let expected = basis_index_or_error(&action.basis, expected_point, &mut work)?;
        if supplied[i] != expected {
            return Err(format!(
                "supplied permutation is not translation-by-G at basis index {i}"
            ));
        }
    }
    extract_target(instance, action)
}

fn basis_index_or_error(
    basis: &CoordinateBasis,
    point: Pt,
    work: &mut Work,
) -> Result<usize, String> {
    basis
        .locate(point, work)
        .ok_or_else(|| "translation image left the coordinate basis".into())
}

fn exact_dense_rank_control(
    instance: &PublicInstance,
    action: &ActionCertificate,
    rank_cap: usize,
) -> Result<Value, String> {
    let r = instance.subgroup_order as usize;
    let entries = r
        .checked_mul(r)
        .ok_or_else(|| "dense control dimension overflow".to_string())?;
    let mut work = action.work.clone();
    let mut matrix = vec![0u64; entries];
    work.dense_table_writes += entries as u64;
    for i in 0..r {
        matrix[i * r + action.images[i]] = 1;
        work.dense_table_writes += 1;
    }

    let mut rank = 0usize;
    for column in 0..r {
        let mut pivot = None;
        for row in column..r {
            work.field_operations += 1;
            if matrix[row * r + column] != 0 {
                pivot = Some(row);
                break;
            }
        }
        let Some(pivot) = pivot else {
            continue;
        };
        if pivot != column {
            for j in column..r {
                matrix.swap(column * r + j, pivot * r + j);
            }
        }
        let pivot_value = matrix[column * r + column];
        if pivot_value != 1 {
            let inverse = instance.curve.f.inv(pivot_value);
            work.field_operations += field_power_work(instance.curve.f.q - 2);
            for j in column..r {
                matrix[column * r + j] = instance.curve.f.mul(matrix[column * r + j], inverse);
                work.field_operations += 1;
            }
        }
        for row in column + 1..r {
            work.field_operations += 1;
            let factor = matrix[row * r + column];
            if factor == 0 {
                continue;
            }
            for j in column..r {
                let product = instance.curve.f.mul(factor, matrix[column * r + j]);
                matrix[row * r + j] = instance.curve.f.sub(matrix[row * r + j], product);
                work.field_operations += 2;
            }
        }
        rank += 1;
    }
    Ok(json!({
        "kind": "charged_full_materialization_control",
        "rows": r,
        "columns": r,
        "dense_entries": entries,
        "exact_rank_over_coordinate_field": rank,
        "rank_cap": rank_cap,
        "exact_low_rank_compression": rank <= rank_cap,
        "decision": if rank <= rank_cap { "RETAIN_FOR_EXTRACTOR" } else { "KILL_FULL_RANK" },
        "work": work.json(),
    }))
}

#[derive(Clone, Debug)]
struct SpectralField {
    field: FastField,
    modulus: u64,
    zeta: u64,
    setup_work: Work,
}

fn spectral_field(r: u64) -> Result<SpectralField, String> {
    let mut work = Work::default();
    let mut k = 1u64;
    let modulus = loop {
        let candidate = k
            .checked_mul(r)
            .and_then(|value| value.checked_add(1))
            .ok_or_else(|| "spectral modulus search overflow".to_string())?;
        if candidate >= 5 && !candidate.is_multiple_of(2) {
            work.field_operations += primality_trial_work(candidate);
            if is_prime(candidate) {
                break candidate;
            }
        }
        k += 1;
    };
    let field = FastField::new(modulus).ok_or("spectral modulus exceeds FastField")?;
    work.field_operations += 8;
    let mut found = None;
    for generator in 2..modulus {
        let candidate = field.to_mont(generator);
        work.field_operations += 1;
        let zeta = field.pow(candidate, k);
        work.field_operations += field_power_work(k);
        if zeta == field.one() {
            continue;
        }
        let order_check = field.pow(zeta, r);
        work.field_operations += field_power_work(r);
        if order_check == field.one() {
            found = Some(zeta);
            break;
        }
    }
    let zeta = found.ok_or("no primitive r-th root found")?;
    Ok(SpectralField {
        field,
        modulus,
        zeta,
        setup_work: work,
    })
}

fn multiplicative_bsgs(
    spectral: &SpectralField,
    target: u64,
    r: u64,
) -> Result<(u64, Work), String> {
    let field = spectral.field;
    let m = integer_sqrt_ceil(r);
    let mut work = Work::default();
    let mut babies = HashMap::with_capacity(m as usize);
    let mut current = field.one();
    for j in 0..m {
        let canonical = field.from_mont(current);
        work.field_operations += 1;
        work.hash_table_lookups += 1;
        babies.entry(canonical).or_insert(j);
        work.hash_table_writes += 1;
        current = field.mul(current, spectral.zeta);
        work.field_operations += 1;
    }
    let stride = field.pow(spectral.zeta, m);
    work.field_operations += field_power_work(m);
    let inverse_stride = field.inv(stride);
    work.field_operations += field_power_work(field.modulus() - 2);
    let mut giant = target;
    for i in 0..=m {
        let canonical = field.from_mont(giant);
        work.field_operations += 1;
        work.hash_table_lookups += 1;
        if let Some(&j) = babies.get(&canonical) {
            let candidate = i * m + j;
            if candidate < r && field.pow(spectral.zeta, candidate) == target {
                work.field_operations += field_power_work(candidate);
                return Ok((candidate, work));
            }
        }
        giant = field.mul(giant, inverse_stride);
        work.field_operations += 1;
    }
    Err("spectral eigencomponent is outside the expected cyclic subgroup".into())
}

fn extract_target(instance: &PublicInstance, action: &ActionCertificate) -> Result<Value, String> {
    let r = instance.subgroup_order;
    let spectral = spectral_field(r)?;
    let mut work = action.work.clone();
    work.field_operations += instance.curve.f.q + primality_trial_work(instance.curve.f.q);
    work.accumulate(&spectral.setup_work);

    let target_basis_index = action
        .basis
        .locate(instance.target, &mut work)
        .ok_or("target left the coordinate basis")?;
    let mut component = spectral.field.zero();
    for (i, &point) in action.basis.points.iter().enumerate() {
        let character = spectral
            .field
            .pow(spectral.zeta, action.orbit_indices[i] as u64);
        work.field_operations += field_power_work(action.orbit_indices[i] as u64);
        let basis_value = if point == instance.target {
            spectral.field.one()
        } else {
            spectral.field.zero()
        };
        let term = spectral.field.mul(basis_value, character);
        component = spectral.field.add(component, term);
        work.field_operations += 2;
    }
    let target_orbit = action.orbit_indices[target_basis_index] as u64;
    let table_derived_component = spectral.field.pow(spectral.zeta, target_orbit);
    work.field_operations += field_power_work(target_orbit);
    if table_derived_component != component {
        return Err("spectral component/table cross-check mismatch".into());
    }
    let (recovered, bsgs_work) = multiplicative_bsgs(&spectral, component, r)?;
    work.accumulate(&bsgs_work);
    if recovered == 0 {
        return Err("extractor returned the excluded zero scalar".into());
    }
    let verified = instance.curve.mul(instance.generator, recovered) == instance.target;
    work.scalar_multiplication_group_operations += scalar_multiplication_work(recovered);
    if !verified {
        return Err("recovered scalar failed the coordinate certificate".into());
    }
    let wrong = if recovered + 1 == r { 1 } else { recovered + 1 };
    let wrong_rejected = instance.curve.mul(instance.generator, wrong) != instance.target;
    work.scalar_multiplication_group_operations += scalar_multiplication_work(wrong);
    if !wrong_rejected {
        return Err("wrong-d null was accepted".into());
    }
    let total = work.total();
    let below = (total as u128) * (total as u128) < r as u128;
    Ok(json!({
        "spectral_modulus": spectral.modulus,
        "spectral_root_is_exact": true,
        "target_coordinate": point_json(instance.target),
        "eigencomponent_certificate": "pass",
        "recovered_scalar": recovered,
        "coordinate_recovery_certificate": "pass",
        "wrong_d": wrong,
        "wrong_d_rejected": wrong_rejected,
        "complete_path_includes_action_certificate": true,
        "public_orbit_log_table_entries": r,
        "target_orbit_table_lookup_before_bsgs": true,
        "scalar_available_from_table_before_bsgs": true,
        "coordinate_specific_extractor": false,
        "work": work.json(),
        "work_squared": ((total as u128) * (total as u128)).to_string(),
        "subgroup_order": r,
        "below_sqrt_r": below,
        "floor_sqrt_r": integer_sqrt_floor(r),
        "decision": if below { "CERTIFIED_SUB_RHO" } else { "KILL_FULL_COST" },
        "solver_class": "generic cyclic spectral diagonalization plus multiplicative BSGS control",
    }))
}

fn point_json(point: Pt) -> Value {
    match point {
        Pt::Inf => json!({"infinity": true}),
        Pt::Aff(x, y) => json!({"infinity": false, "x": x, "y": y}),
    }
}

#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct CurveSpec {
    label: String,
    p: u64,
    a: u64,
    b: u64,
    gx: u64,
    gy: u64,
    r: u64,
    targets: String,
    dense_materialization_control: bool,
    dense_rank_cap: usize,
    random_permutations: usize,
}

impl CurveSpec {
    fn curve(&self) -> Curve {
        Curve::short_weierstrass(
            Gf::prime(self.p),
            self.a,
            self.b,
            &format!("translation-compression:{}", self.label),
        )
    }

    fn public(&self, target: Pt) -> PublicInstance {
        PublicInstance {
            curve: self.curve(),
            generator: Pt::Aff(self.gx, self.gy),
            target,
            subgroup_order: self.r,
        }
    }
}

fn required_string<'a>(value: &'a Value, key: &str) -> Result<&'a str, String> {
    value
        .get(key)
        .and_then(Value::as_str)
        .ok_or_else(|| format!("missing string field {key}"))
}

fn sha256_bytes(bytes: &[u8]) -> String {
    hex::encode(Sha256::digest(bytes))
}

fn canonical_sha256(value: &Value) -> String {
    sha256_bytes(serde_json::to_string(value).unwrap().as_bytes())
}

fn child_seed(seeds: &Value, stream: &str) -> Result<u64, String> {
    let master = required_string(seeds, "master_seed_hex")?;
    if master.len() != 64 || !master.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err("master seed must be 64 hexadecimal characters".into());
    }
    let mut hasher = Sha256::new();
    hasher.update(b"translation-compression-20261223/v1");
    hasher.update([0]);
    hasher.update(stream.as_bytes());
    hasher.update([0]);
    hasher.update(master.as_bytes());
    let digest = hasher.finalize();
    Ok(u64::from_be_bytes(digest[..8].try_into().unwrap()))
}

fn validate_manifests(protocol: &Value, seeds: &Value, seed_bytes: &[u8]) -> Result<(), String> {
    if required_string(protocol, "schema")? != "translation-compression.protocol/v1"
        || required_string(seeds, "schema")? != "translation-compression.seeds/v1"
        || required_string(protocol, "study_id")? != "translation-compression-20261223"
        || required_string(seeds, "study_id")? != "translation-compression-20261223"
    {
        return Err("protocol/seed schema or study identity mismatch".into());
    }
    let actual = sha256_bytes(seed_bytes);
    if required_string(protocol, "seed_manifest_sha256")? != actual {
        return Err(format!("seed manifest hash mismatch: actual {actual}"));
    }
    let listed: Vec<&str> = seeds["streams"]
        .as_array()
        .ok_or("seed streams must be an array")?
        .iter()
        .map(|stream| required_string(stream, "name"))
        .collect::<Result<_, _>>()?;
    let mut unique = listed.clone();
    unique.sort_unstable();
    unique.dedup();
    if unique.len() != listed.len() {
        return Err("duplicate logical seed stream".into());
    }
    Ok(())
}

fn run_curve_panel(spec: &CurveSpec, seeds: &Value) -> Result<Value, String> {
    let generator = Pt::Aff(spec.gx, spec.gy);
    let probe = spec.public(generator);
    let action = certify_translation(&probe)?;
    let r = spec.r;

    let mut targets = Vec::new();
    if spec.targets == "every nonzero d from 1 through 198, generated by the evaluator" {
        for expected in 1..r {
            targets.push((expected, probe.curve.mul(generator, expected)));
        }
    } else if spec.targets
        == "four d values derived from the frozen target streams; d remains in evaluator custody"
    {
        for i in 0..4 {
            let stream = format!("{}/target/{i}", spec.label);
            let mut rng = Rng64::new(child_seed(seeds, &stream)?);
            let expected = 1 + rng.below(r - 1);
            targets.push((expected, probe.curve.mul(generator, expected)));
        }
    } else {
        return Err(format!(
            "unrecognized frozen target rule for {}",
            spec.label
        ));
    }

    let mut rows = Vec::new();
    for (expected, target) in targets {
        let instance = spec.public(target);
        let mut row = extract_target(&instance, &action)?;
        row["expected_scalar_fixture_only"] = json!(expected);
        row["expected_matches"] = json!(row["recovered_scalar"] == json!(expected));
        if row["expected_matches"] != json!(true) {
            return Err(format!("target mismatch at fixture scalar {expected}"));
        }
        rows.push(row);
    }

    let dense = if spec.dense_materialization_control {
        Some(exact_dense_rank_control(
            &probe,
            &action,
            spec.dense_rank_cap,
        )?)
    } else {
        None
    };

    let mut nulls = Vec::new();
    for i in 0..spec.random_permutations {
        let stream = format!("{}/random-permutation/{i}", spec.label);
        let mut rng = Rng64::new(child_seed(seeds, &stream)?);
        let mut permutation: Vec<usize> = (0..r as usize).collect();
        for j in (1..permutation.len()).rev() {
            permutation.swap(j, rng.below(j as u64 + 1) as usize);
        }
        let mut rejected_at = None;
        for (basis_index, &image) in permutation.iter().enumerate() {
            let expected = action.images[basis_index];
            if image != expected {
                rejected_at = Some(basis_index);
                break;
            }
        }
        let rejected = rejected_at.is_some();
        let extractor_error =
            match extract_target_with_supplied_permutation(&probe, &action, &permutation) {
                Ok(_) => return Err(format!("random permutation null {stream} was accepted")),
                Err(error) => error,
            };
        if !rejected {
            return Err(format!("random permutation null {stream} was accepted"));
        }
        nulls.push(json!({
            "stream": stream,
            "translation_certificate_rejected": rejected,
            "first_mismatch_basis_index": rejected_at,
            "extractor_api_called": true,
            "extractor_api_rejected": true,
            "extractor_api_error": extractor_error,
            "spectral_extraction_refused": true,
        }));
    }

    let all_recovered = rows.iter().all(|row| row["expected_matches"] == true);
    let all_wrong_rejected = rows.iter().all(|row| row["wrong_d_rejected"] == true);
    let any_below = rows.iter().any(|row| row["below_sqrt_r"] == true);
    let minimum_work = rows
        .iter()
        .map(|row| row["work"]["charged_total"].as_u64().unwrap())
        .min()
        .unwrap();
    let dense_full_rank = dense
        .as_ref()
        .is_none_or(|control| control["exact_rank_over_coordinate_field"] == json!(r as usize));
    Ok(json!({
        "label": spec.label,
        "curve": {"p": spec.p, "a": spec.a, "b": spec.b, "r": r},
        "generator": point_json(generator),
        "coordinate_basis_size": action.basis.points.len(),
        "translation_certificate": {
            "status": "pass",
            "scalar_multiplication_cross_check": "pass",
            "permutation_nonzeros": r,
            "storage_class": "linear in r",
            "coordinate_basis_entries": action.basis.points.len(),
            "image_index_entries": action.images.len(),
            "public_orbit_log_entries": action.orbit_indices.len(),
            "transient_orbit_hash_entries": r,
            "work": action.work.json(),
        },
        "on_the_fly_representation": {
            "group_law_rule_input_points": 2,
            "complete_certificate_storage": "linear in r; full basis, image vector, and public orbit/log table are retained",
            "dense_entries_avoided": (r as u128 * r as u128).to_string(),
            "exact_action": true,
            "complete_certificate_work": action.work.total(),
            "below_sqrt_r_before_extraction": (action.work.total() as u128 * action.work.total() as u128) < r as u128,
        },
        "dense_control": dense,
        "target_count": rows.len(),
        "targets": rows,
        "random_permutation_nulls": nulls,
        "all_targets_recovered": all_recovered,
        "all_wrong_d_rejected": all_wrong_rejected,
        "dense_full_rank": dense_full_rank,
        "minimum_complete_recovery_work": minimum_work,
        "any_certified_sub_rho_recovery": any_below,
        "decision": if any_below { "ESCALATE" } else if dense_full_rank { "KILL_FULL_RANK_AND_FULL_COST" } else { "KILL_FULL_COST" },
    }))
}

#[cfg(test)]
fn run_panel(protocol: &Value, seeds: &Value, seed_bytes: &[u8]) -> Result<Value, String> {
    run_panel_with_binding(protocol, seeds, &[], seed_bytes)
}

fn run_panel_with_binding(
    protocol: &Value,
    seeds: &Value,
    protocol_bytes: &[u8],
    seed_bytes: &[u8],
) -> Result<Value, String> {
    validate_manifests(protocol, seeds, seed_bytes)?;
    let specs: Vec<CurveSpec> = serde_json::from_value(protocol["curves"].clone())
        .map_err(|error| format!("parse frozen curves: {error}"))?;
    let mut curves = Vec::new();
    for spec in &specs {
        curves.push(run_curve_panel(spec, seeds)?);
    }
    let escalate = curves.iter().any(|curve| curve["decision"] == "ESCALATE");
    Ok(json!({
        "schema": "translation-compression.result/v1",
        "operation": "translation-compression",
        "status": "complete",
        "study_id": "translation-compression-20261223",
        "protocol_sha256": if protocol_bytes.is_empty() { Value::Null } else { json!(sha256_bytes(protocol_bytes)) },
        "seed_manifest_sha256": sha256_bytes(seed_bytes),
        "claim_status": "[pcc:unverified]",
        "curves": curves,
        "certified_sub_rho_construction_recovery": escalate,
        "overall_decision": if escalate { "ESCALATE" } else { "KILL_FULL_RANK_AND_FULL_COST" },
        "scope": "exact public-toy operation-count controls; no universal impossibility or production ECDLP claim",
    }))
}

fn read_json(path: &Path) -> Result<(Value, Vec<u8>), String> {
    let bytes = std::fs::read(path).map_err(|error| format!("read {}: {error}", path.display()))?;
    let value = serde_json::from_slice(&bytes)
        .map_err(|error| format!("parse {}: {error}", path.display()))?;
    Ok((value, bytes))
}

fn write_new(path: &Path, value: &Value) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)
            .map_err(|error| format!("create {}: {error}", parent.display()))?;
    }
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|error| format!("create {}: {error}", path.display()))?;
    serde_json::to_writer_pretty(&mut file, value).map_err(|error| error.to_string())?;
    file.write_all(b"\n").map_err(|error| error.to_string())
}

#[derive(Args)]
pub struct TranslationCompressionArgs {
    #[arg(long)]
    pub protocol: PathBuf,
    #[arg(long)]
    pub seeds: PathBuf,
    #[arg(long)]
    pub output: PathBuf,
}

#[derive(Args)]
pub struct TranslationCompressionReplayArgs {
    #[arg(long)]
    pub protocol: PathBuf,
    #[arg(long)]
    pub seeds: PathBuf,
    #[arg(long)]
    pub input: PathBuf,
    #[arg(long)]
    pub output: PathBuf,
}

pub fn run_cli(args: &TranslationCompressionArgs) -> Result<Value, String> {
    let (protocol, protocol_bytes) = read_json(&args.protocol)?;
    let (seeds, seed_bytes) = read_json(&args.seeds)?;
    let report = run_panel_with_binding(&protocol, &seeds, &protocol_bytes, &seed_bytes)?;
    write_new(&args.output, &report)?;
    Ok(report)
}

pub fn replay_cli(args: &TranslationCompressionReplayArgs) -> Result<Value, String> {
    let (protocol, protocol_bytes) = read_json(&args.protocol)?;
    let (seeds, seed_bytes) = read_json(&args.seeds)?;
    let (original, _) = read_json(&args.input)?;
    let replay = run_panel_with_binding(&protocol, &seeds, &protocol_bytes, &seed_bytes)?;
    let matches = original == replay;
    let report = json!({
        "schema": "translation-compression.replay/v1",
        "operation": "translation-compression-replay",
        "status": if matches { "complete" } else { "replay_mismatch" },
        "canonical_mathematical_json_match": matches,
        "original_sha256": canonical_sha256(&original),
        "replay_sha256": canonical_sha256(&replay),
        "coordinate_only_inputs": true,
        "separate_process_replay": true,
        "same_implementation_deterministic_reproduction": true,
        "independent_verifier": false,
        "claim_status": "[pcc:unverified]",
    });
    if !matches {
        return Err(
            "deterministic reproduction differed from the original mathematical report".into(),
        );
    }
    write_new(&args.output, &report)?;
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn manifests() -> (Value, Value, Vec<u8>) {
        let protocol: Value = serde_json::from_str(include_str!(
            "../../../research/translation_compression_20261223/PROTOCOL.json"
        ))
        .unwrap();
        let seed_bytes =
            include_bytes!("../../../research/translation_compression_20261223/SEEDS.json")
                .to_vec();
        let seeds: Value = serde_json::from_slice(&seed_bytes).unwrap();
        (protocol, seeds, seed_bytes)
    }

    fn small_spec() -> CurveSpec {
        let (protocol, _, _) = manifests();
        serde_json::from_value::<Vec<CurveSpec>>(protocol["curves"].clone()).unwrap()[0].clone()
    }

    #[test]
    fn coordinate_action_and_dense_rank_are_exact() {
        let spec = small_spec();
        let instance = spec.public(Pt::Aff(spec.gx, spec.gy));
        let action = certify_translation(&instance).unwrap();
        assert_eq!(action.images.len(), 199);
        assert_eq!(action.orbit_indices.len(), 199);
        let dense = exact_dense_rank_control(&instance, &action, 8).unwrap();
        assert_eq!(dense["exact_rank_over_coordinate_field"], 199);
        assert_eq!(dense["exact_low_rank_compression"], false);
        assert_eq!(dense["work"]["dense_table_writes"], 199 * 199 + 199);
        assert_eq!(dense["decision"], "KILL_FULL_RANK");
    }

    #[test]
    fn spectral_extractor_recovers_and_wrong_d_fails() {
        let spec = small_spec();
        let probe = spec.public(Pt::Aff(spec.gx, spec.gy));
        let action = certify_translation(&probe).unwrap();
        for expected in [1, 2, 17, 198] {
            let target = probe.curve.mul(probe.generator, expected);
            let row = extract_target(&spec.public(target), &action).unwrap();
            assert_eq!(row["recovered_scalar"], expected);
            let total = row["work"]["charged_total"].as_u64().unwrap() as u128;
            assert_eq!(
                row["work_squared"].as_str().unwrap(),
                (total * total).to_string()
            );
            assert_eq!(row["scalar_available_from_table_before_bsgs"], true);
            assert_eq!(row["coordinate_specific_extractor"], false);
            assert_eq!(row["wrong_d_rejected"], true);
            if expected == 198 {
                assert_eq!(row["wrong_d"], 1);
            }
            assert_eq!(row["below_sqrt_r"], false);
        }
    }

    #[test]
    fn frozen_panel_has_exhaustive_small_control_and_large_no_dense_path() {
        let (protocol, seeds, seed_bytes) = manifests();
        let report = run_panel(&protocol, &seeds, &seed_bytes).unwrap();
        assert_eq!(report["overall_decision"], "KILL_FULL_RANK_AND_FULL_COST");
        assert_eq!(report["certified_sub_rho_construction_recovery"], false);
        assert_eq!(report["curves"][0]["target_count"], 198);
        assert_eq!(report["curves"][0]["all_targets_recovered"], true);
        assert_eq!(report["curves"][0]["all_wrong_d_rejected"], true);
        assert!(report["curves"][0]["targets"]
            .as_array()
            .unwrap()
            .iter()
            .all(|row| { (1..=198).contains(&row["wrong_d"].as_u64().unwrap()) }));
        assert_eq!(
            report["curves"][0]["random_permutation_nulls"]
                .as_array()
                .unwrap()
                .len(),
            2
        );
        assert!(report["curves"][0]["random_permutation_nulls"]
            .as_array()
            .unwrap()
            .iter()
            .all(|null| {
                null["extractor_api_called"] == true
                    && null["extractor_api_rejected"] == true
                    && null["spectral_extraction_refused"] == true
            }));
        assert_eq!(
            report["curves"][0]["translation_certificate"]["storage_class"],
            "linear in r"
        );
        assert_eq!(
            report["curves"][0]["translation_certificate"]["public_orbit_log_entries"],
            199
        );
        assert_eq!(report["curves"][1]["target_count"], 4);
        assert_eq!(report["curves"][1]["dense_control"], Value::Null);
        assert_eq!(report["curves"][1]["all_targets_recovered"], true);
        let replay = run_panel(&protocol, &seeds, &seed_bytes).unwrap();
        assert_eq!(report, replay);
    }

    #[test]
    fn integer_square_roots_and_prime_root_fields_are_checked() {
        for n in [5, 15, 16, 17, 199, 10039] {
            let floor = integer_sqrt_floor(n);
            assert!(floor * floor <= n);
            assert!((floor + 1) * (floor + 1) > n);
        }
        for r in [199, 10039] {
            let spectral = spectral_field(r).unwrap();
            assert!((spectral.modulus - 1).is_multiple_of(r));
            assert_ne!(spectral.zeta, spectral.field.one());
            assert_eq!(spectral.field.pow(spectral.zeta, r), spectral.field.one());
        }
    }
}
