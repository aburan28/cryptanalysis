//! Build-only census of all four cofactor-pullback circuits on blind-0.
use std::{fs::OpenOptions, io::Write, path::Path, time::Instant};

use cryptanalysis_suite::{
    binary_ecc::{BinaryPoint, F2mElement},
    cryptanalysis::{
        cofactor_pullback_sat::{encode_pullback_five_s3, pullback_targets},
        ecc2k130_index_calculus::{curve, DEGREE},
        projected_five_union_sat::encode_projected_five_union_s3_masked_karatsuba128,
    },
};
use num_bigint::BigUint;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

const PANEL_SHA256: &str = "1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a";

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 {
        return Err("usage: ecc2k130_pullback_census PANEL RECEIPT".into());
    }
    let panel_bytes = std::fs::read(&args[1])?;
    let panel_sha = format!("{:x}", Sha256::digest(&panel_bytes));
    if panel_sha != PANEL_SHA256 {
        return Err("panel hash differs from frozen four-target panel".into());
    }
    let panel: Value = serde_json::from_slice(&panel_bytes)?;
    if panel["schema"] != "ecc2k130.two_arm_ordinary/v1" {
        return Err("wrong panel schema".into());
    }
    let entries = panel["targets"].as_array().ok_or("missing targets")?;
    if entries.len() != 4 {
        return Err("wrong panel size".into());
    }
    let entry = entries
        .iter()
        .find(|v| v["id"] == "blind-0")
        .ok_or("missing blind-0")?;
    let coordinate = |key: &str| -> Result<BigUint, Box<dyn std::error::Error>> {
        let value = BigUint::parse_bytes(
            entry[key].as_str().ok_or("missing coordinate")?.as_bytes(),
            16,
        )
        .ok_or("invalid hex coordinate")?;
        if value.bits() > u64::from(DEGREE) {
            return Err("coordinate exceeds field width".into());
        }
        Ok(value)
    };
    let target = BinaryPoint::Affine {
        x: F2mElement::from_biguint(&coordinate("x_hex")?, DEGREE),
        y: F2mElement::from_biguint(&coordinate("y_hex")?, DEGREE),
    };
    let kc = curve()?;
    let started = Instant::now();
    let mut baseline =
        encode_projected_five_union_s3_masked_karatsuba128(&kc, &target, 5, [false; 5])?;
    let baseline_lowered = baseline.solver.lower_short_xors_to_cnf(4)?;
    let baseline_s = started.elapsed().as_secs_f64();
    let baseline_counts = json!({
        "vars":baseline.solver.n_vars(),
        "clauses":baseline.solver.n_original_clauses(),
        "xors":baseline.solver.n_xors(),
        "lowered_xors":baseline_lowered.0,
        "added_clauses":baseline_lowered.1,
        "setup_s":baseline_s,
    });
    drop(baseline);
    let pullbacks = pullback_targets(&kc, &target)?;
    let mut branches = Vec::new();
    for (index, branch_target) in pullbacks.iter().enumerate() {
        let branch_start = Instant::now();
        let mut encoding = encode_pullback_five_s3(&kc, &target, index, 5)?;
        let lowered = encoding.solver.lower_short_xors_to_cnf(4)?;
        let BinaryPoint::Affine { x, y } = branch_target else {
            return Err("pullback target unexpectedly identity".into());
        };
        branches.push(json!({
            "index":index,
            "target_x_hex":format!("{:x}",x.to_biguint()),
            "target_y_hex":format!("{:x}",y.to_biguint()),
            "vars":encoding.solver.n_vars(),
            "clauses":encoding.solver.n_original_clauses(),
            "xors":encoding.solver.n_xors(),
            "lowered_xors":lowered.0,
            "added_clauses":lowered.1,
            "setup_s":branch_start.elapsed().as_secs_f64(),
        }));
    }
    let report = json!({
        "schema":"ecc2k130.pullback_census/v1",
        "panel_sha256":panel_sha,
        "target_id":"blind-0",
        "baseline":baseline_counts,
        "branches":branches,
        "total_s":started.elapsed().as_secs_f64(),
    });
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(&args[2]))?;
    serde_json::to_writer_pretty(&mut file, &report)?;
    file.write_all(b"\n")?;
    file.sync_all()?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}
