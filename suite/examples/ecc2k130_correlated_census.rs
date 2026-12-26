//! Build-only, coordinate-input circuit census for the frozen blind-0 target.
use std::{fs::OpenOptions, io::Write, path::Path, time::Instant};

use cryptanalysis_suite::{
    binary_ecc::{BinaryPoint, F2mElement},
    cryptanalysis::{
        ecc2k130_index_calculus::{curve, DEGREE},
        projected_five_union_sat::{
            encode_projected_five_union_s3_correlated_source,
            encode_projected_five_union_s3_masked_karatsuba128,
        },
    },
};
use num_bigint::BigUint;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

const PANEL_SHA256: &str = "1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a";
const MASK: [bool; 5] = [false, true, false, true, false];

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 {
        return Err("usage: ecc2k130_correlated_census PANEL RECEIPT".into());
    }
    let panel_path = Path::new(&args[1]);
    let receipt_path = Path::new(&args[2]);
    let data = std::fs::read(panel_path)?;
    let panel_sha = format!("{:x}", Sha256::digest(&data));
    if panel_sha != PANEL_SHA256 {
        return Err("panel hash differs from the frozen ordinary-target panel".into());
    }
    let panel: Value = serde_json::from_slice(&data)?;
    if panel["schema"] != "ecc2k130.two_arm_ordinary/v1" {
        return Err("wrong panel schema".into());
    }
    let entries = panel["targets"].as_array().ok_or("missing targets")?;
    if entries.len() != 4 {
        return Err("wrong target count".into());
    }
    let entry = entries
        .iter()
        .find(|v| v["id"] == "blind-0")
        .ok_or("missing blind-0")?;
    let coordinate = |key: &str| -> Result<BigUint, Box<dyn std::error::Error>> {
        let hex = entry[key].as_str().ok_or("missing coordinate")?;
        let value = BigUint::parse_bytes(hex.as_bytes(), 16).ok_or("invalid coordinate")?;
        if value.bits() > u64::from(DEGREE) {
            return Err("coordinate exceeds field".into());
        }
        Ok(value)
    };
    let target = BinaryPoint::Affine {
        x: F2mElement::from_biguint(&coordinate("x_hex")?, DEGREE),
        y: F2mElement::from_biguint(&coordinate("y_hex")?, DEGREE),
    };
    let kc = curve()?;
    let started = Instant::now();
    let mut baseline = encode_projected_five_union_s3_masked_karatsuba128(&kc, &target, 5, MASK)?;
    let baseline_lowered = baseline.solver.lower_short_xors_to_cnf(4)?;
    let baseline_s = started.elapsed().as_secs_f64();
    let baseline_counts = json!({
        "vars": baseline.solver.n_vars(),
        "clauses": baseline.solver.n_original_clauses(),
        "xors": baseline.solver.n_xors(),
        "lowered_xors": baseline_lowered.0,
        "added_clauses": baseline_lowered.1,
    });
    drop(baseline);
    let candidate_start = Instant::now();
    let mut candidate = encode_projected_five_union_s3_correlated_source(&kc, &target, 5, MASK)?;
    let candidate_lowered = candidate.solver.lower_short_xors_to_cnf(4)?;
    let candidate_s = candidate_start.elapsed().as_secs_f64();
    let candidate_counts = json!({
        "vars": candidate.solver.n_vars(),
        "clauses": candidate.solver.n_original_clauses(),
        "xors": candidate.solver.n_xors(),
        "lowered_xors": candidate_lowered.0,
        "added_clauses": candidate_lowered.1,
    });
    let report = json!({
        "schema": "ecc2k130.correlated_census/v1",
        "panel_sha256": panel_sha,
        "target_id": "blind-0",
        "mask": MASK,
        "baseline": baseline_counts,
        "candidate": candidate_counts,
        "baseline_setup_s": baseline_s,
        "candidate_setup_s": candidate_s,
        "total_s": started.elapsed().as_secs_f64(),
    });
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(receipt_path)?;
    serde_json::to_writer_pretty(&mut file, &report)?;
    file.write_all(b"\n")?;
    file.sync_all()?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}
