//! Exact read-only census of F union (1 + Frobenius)F on ECC2K-130.
//! Input shards are hash-bound by the committed weight-five manifests.

use std::{
    collections::{HashMap, HashSet},
    fs::OpenOptions,
    io::Write,
    path::{Path, PathBuf},
    time::Instant,
};

use cryptanalysis_suite::{
    binary_ecc::{curve::point_neg, BinaryPoint, F2mElement},
    cryptanalysis::{
        ecc2k130_index_calculus::{
            adjacent_frobenius_sum_x, curve, projected_normal_orbit_key, CheckpointBasis, DEGREE,
        },
        koblitz_index_calculus::points_with_x,
    },
};
use num_bigint::BigUint;
use num_traits::One;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

const MANIFESTS: [&str; 5] = [
    include_str!("../docs/ic/runs/ecc2k130-weight5-census-20261225/batch-00-08.json"),
    include_str!("../docs/ic/runs/ecc2k130-weight5-census-20261225/batch-08-16.json"),
    include_str!("../docs/ic/runs/ecc2k130-weight5-census-20261225/batch-16-24.json"),
    include_str!("../docs/ic/runs/ecc2k130-weight5-census-20261225/batch-24-32.json"),
    include_str!("../docs/ic/runs/ecc2k130-weight5-census-20261225/batch-32-37.json"),
];

fn field_key(value: &str) -> Result<BigUint, String> {
    let key = BigUint::parse_bytes(value.as_bytes(), 16).ok_or("invalid orbit hex")?;
    if key.bits() > u64::from(DEGREE) {
        return Err("projected orbit key exceeds field width".into());
    }
    Ok(key)
}

fn check_group(
    kc: &cryptanalysis_suite::cryptanalysis::koblitz_index_calculus::KoblitzCurve,
    x: &F2mElement,
    mapped_x: &F2mElement,
) -> Result<(), String> {
    let point = points_with_x(&kc.curve, x)
        .into_iter()
        .next()
        .ok_or("projected orbit key has no curve lift")?;
    if kc.mul(&point, &kc.subgroup_order) != BinaryPoint::Infinity {
        return Err("projected orbit key is outside the prime subgroup".into());
    }
    let direct = kc.add(&point, &kc.frobenius(&point));
    let coefficient = (&kc.lambda + BigUint::one()) % &kc.subgroup_order;
    if direct != kc.mul(&point, &coefficient) {
        return Err("adjacent Frobenius group coefficient mismatch".into());
    }
    match direct {
        BinaryPoint::Affine { x, .. } if &x == mapped_x => Ok(()),
        _ => Err("adjacent Frobenius abscissa mismatch".into()),
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 {
        return Err("usage: ecc2k130_adjacent_union_census SHARD_DIR OUTPUT.json".into());
    }
    let started = Instant::now();
    let shard_dir = Path::new(&args[1]);
    let output = PathBuf::from(&args[2]);
    if output.exists() {
        return Err("refusing to overwrite census output".into());
    }
    let kc = curve()?;
    let basis = CheckpointBasis::new()?;
    let mut manifests = vec![Value::Null; 37];
    for encoded in MANIFESTS {
        let batch: Value = serde_json::from_str(encoded)?;
        for shard in batch["shards"].as_array().ok_or("invalid batch manifest")? {
            let number = shard["number"].as_u64().ok_or("invalid shard number")? as usize;
            if number >= manifests.len() || !manifests[number].is_null() {
                return Err("duplicate or out-of-range shard number".into());
            }
            manifests[number] = shard.clone();
        }
    }
    if manifests.iter().any(Value::is_null) {
        return Err("incomplete shard manifest coverage".into());
    }

    let mut original = HashSet::new();
    let mut transformed = HashMap::new();
    let mut total_records = 0usize;
    let mut projected_records = 0usize;
    let mut spot_checks = 0usize;
    let mut raw_bytes = 0usize;
    for (number, shard) in manifests.iter().enumerate() {
        let filename = shard["file"].as_str().ok_or("invalid shard filename")?;
        if !filename.starts_with(&format!("shard-{number:02}-")) || filename.contains('/') {
            return Err("shard filename does not match ordinal".into());
        }
        let bytes = std::fs::read(shard_dir.join(filename))?;
        if bytes.len() as u64 != shard["bytes"].as_u64().ok_or("invalid byte count")? {
            return Err("shard byte count mismatch".into());
        }
        let digest = format!("{:x}", Sha256::digest(&bytes));
        if digest != shard["sha256"].as_str().ok_or("invalid digest")? {
            return Err("shard SHA-256 mismatch".into());
        }
        raw_bytes += bytes.len();
        let content = std::str::from_utf8(&bytes)?;
        let mut lines = content.lines();
        let start = shard["start"].as_u64().ok_or("invalid start")? as usize;
        let records = shard["records"].as_u64().ok_or("invalid record count")? as usize;
        let limit = records;
        if lines.next()
            != Some(
                format!("# ecc2k130 projected normal weight<=5 start={start} limit={limit}")
                    .as_str(),
            )
            || lines.next() != Some("# index\tseed_hex\tlifts\tprojected_orbit_key_or_status")
        {
            return Err("shard header mismatch".into());
        }
        for index in start..start + records {
            let line = lines.next().ok_or("missing shard record")?;
            let fields: Vec<_> = line.split('\t').collect();
            if fields.len() != 4 || fields[0] != index.to_string() {
                return Err("out-of-order shard record".into());
            }
            total_records += 1;
            if fields[3] == "no_lift" || fields[3] == "identity" {
                continue;
            }
            if fields[2] != "2" {
                return Err("projected orbit record lacks two rational signs".into());
            }
            let key = field_key(fields[3])?;
            let x = basis.from_coordinates(&key)?;
            let mapped_x = adjacent_frobenius_sum_x(&x, &kc)?;
            if projected_records % 100_000 == 0 {
                check_group(&kc, &x, &mapped_x)?;
                spot_checks += 1;
            }
            let mapped_key = projected_normal_orbit_key(&basis, &mapped_x)?;
            if mapped_key == BigUint::from(0u8)
                || mapped_key == ((BigUint::one() << DEGREE) - BigUint::one())
            {
                return Err("transformed key has a shorter Frobenius orbit".into());
            }
            if transformed.insert(mapped_key, key.clone()).is_some() {
                return Err("two original orbits have the same transformed key".into());
            }
            if !original.insert(key) {
                return Err("duplicate original projected orbit key".into());
            }
            projected_records += 1;
        }
        if lines.next()
            != Some(format!("# END next={} records={records}", start + records).as_str())
            || lines.next().is_some()
        {
            return Err("shard footer mismatch".into());
        }
        eprintln!(
            "shard={number} projected={projected_records} elapsed_s={:.3}",
            started.elapsed().as_secs_f64()
        );
    }
    if total_records != 2_364_078
        || projected_records != 1_181_807
        || original.len() != projected_records
    {
        return Err("complete census count mismatch".into());
    }
    let mut overlap_rows = Vec::new();
    let coefficient = (&kc.lambda + BigUint::one()) % &kc.subgroup_order;
    for (mapped_key, source_key) in transformed
        .iter()
        .filter(|(key, _)| original.contains(*key))
    {
        let source_x = basis.from_coordinates(source_key)?;
        let mapped_x = basis.from_coordinates(mapped_key)?;
        let source = points_with_x(&kc.curve, &source_x)
            .into_iter()
            .next()
            .ok_or("overlap source has no rational lift")?;
        let target = points_with_x(&kc.curve, &mapped_x)
            .into_iter()
            .next()
            .ok_or("overlap target has no rational lift")?;
        let sum = kc.add(&source, &kc.frobenius(&source));
        let mut oriented = target;
        let mut lambda_power = BigUint::one();
        let mut witness = None;
        for power in 0..DEGREE {
            let sign = if oriented == sum {
                Some(1i8)
            } else if point_neg(&oriented) == sum {
                Some(-1i8)
            } else {
                None
            };
            if let Some(sign) = sign {
                let target_coefficient = if sign == 1 {
                    (&kc.subgroup_order - &lambda_power) % &kc.subgroup_order
                } else {
                    lambda_power.clone()
                };
                witness = Some(json!({
                    "source_orbit_key_hex": format!("{source_key:x}"),
                    "target_orbit_key_hex": format!("{mapped_key:x}"),
                    "source_coefficient_hex": format!("{coefficient:x}"),
                    "target_coefficient_hex": format!("{target_coefficient:x}"),
                    "frobenius_power": power,
                    "sign": sign,
                    "exact_group_replay": true,
                }));
                break;
            }
            oriented = kc.frobenius(&oriented);
            lambda_power = (&lambda_power * &kc.lambda) % &kc.subgroup_order;
        }
        overlap_rows.push(witness.ok_or("overlap key failed exact group replay")?);
    }
    overlap_rows.sort_by_key(|row| {
        row["target_orbit_key_hex"]
            .as_str()
            .unwrap_or("")
            .to_owned()
    });
    let overlap = overlap_rows.len();
    let union_orbits = original.len() + transformed.len() - overlap;
    let report = json!({
        "candidate_x_orbits": total_records,
        "source_orbits": original.len(),
        "transformed_inputs": projected_records,
        "transformed_unique_orbits": transformed.len(),
        "reciprocal_orbit_collisions": projected_records - transformed.len(),
        "overlap_orbits": overlap,
        "overlap_rows": overlap_rows,
        "union_orbits": union_orbits,
        "union_signed_points_if_full_length": union_orbits * 262,
        "unchanged_log_columns": original.len(),
        "group_spot_checks": spot_checks,
        "verified_input_bytes": raw_bytes,
        "wall_seconds": started.elapsed().as_secs_f64(),
    });
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)?;
    writeln!(file, "{}", serde_json::to_string_pretty(&report)?)?;
    file.sync_all()?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}
