//! Coordinate-only ECC2K-130 masked five-sum export and independent model replay.
//! An external SAT model is provisional until `verify-model` accepts it.

use std::{
    collections::BTreeSet,
    fs::OpenOptions,
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};

use cryptanalysis_suite::{
    binary_ecc::{BinaryPoint, F2mElement},
    cryptanalysis::{
        binary_semaev_s6::verify_projected_five_sum_with_adjacent,
        ecc2k130_index_calculus::{curve, DEGREE},
        projected_five_union_sat::encode_projected_five_union_s3_masked_karatsuba128,
        sat::write_dimacs_xor,
    },
};
use num_bigint::BigUint;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

fn hash_file(path: &Path) -> Result<String, Box<dyn std::error::Error>> {
    let mut input = std::fs::File::open(path)?;
    let mut digest = Sha256::new();
    let mut buffer = [0u8; 1 << 16];
    loop {
        let read = input.read(&mut buffer)?;
        if read == 0 {
            break;
        }
        digest.update(&buffer[..read]);
    }
    Ok(format!("{:x}", digest.finalize()))
}

fn hex(value: &str) -> Result<BigUint, String> {
    BigUint::parse_bytes(value.as_bytes(), 16).ok_or_else(|| "invalid hex coordinate".into())
}

fn target(panel_path: &Path, id: &str) -> Result<BinaryPoint, Box<dyn std::error::Error>> {
    let panel: Value = serde_json::from_slice(&std::fs::read(panel_path)?)?;
    if panel["schema"] != "ecc2k130.two_arm_ordinary/v1" {
        return Err("wrong panel schema".into());
    }
    let entries = panel["targets"].as_array().ok_or("missing targets")?;
    if entries.len() != 4 {
        return Err("wrong panel length".into());
    }
    let entries: Vec<_> = entries.iter().filter(|entry| entry["id"] == id).collect();
    if entries.len() != 1 {
        return Err("target ID not unique".into());
    }
    let x = hex(entries[0]["x_hex"].as_str().ok_or("missing x coordinate")?)?;
    let y = hex(entries[0]["y_hex"].as_str().ok_or("missing y coordinate")?)?;
    if x.bits() > u64::from(DEGREE) || y.bits() > u64::from(DEGREE) {
        return Err("coordinate exceeds field width".into());
    }
    Ok(BinaryPoint::Affine {
        x: F2mElement::from_biguint(&x, DEGREE),
        y: F2mElement::from_biguint(&y, DEGREE),
    })
}

fn point_json(point: &BinaryPoint) -> Result<Value, String> {
    let BinaryPoint::Affine { x, y } = point else {
        return Err("unexpected identity".into());
    };
    Ok(json!({"x_hex":format!("{:x}",x.to_biguint()),"y_hex":format!("{:x}",y.to_biguint())}))
}

fn write_new(path: &Path, value: &Value) -> Result<(), Box<dyn std::error::Error>> {
    let mut file = OpenOptions::new().write(true).create_new(true).open(path)?;
    serde_json::to_writer_pretty(&mut file, value)?;
    file.write_all(b"\n")?;
    file.sync_all()?;
    Ok(())
}

fn export(
    panel: &Path,
    id: &str,
    xcnf: &Path,
    metadata: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    if metadata.exists() {
        return Err("metadata already exists".into());
    }
    let started = Instant::now();
    let q = target(panel, id)?;
    let kc = curve()?;
    let mut encoding = encode_projected_five_union_s3_masked_karatsuba128(
        &kc,
        &q,
        5,
        [false, true, false, true, false],
    )?;
    let (lowered_xors, added_clauses) = encoding.solver.lower_short_xors_to_cnf(4)?;
    let (seed_starts, branch_vars) = encoding.input_wires();
    let setup_s = started.elapsed().as_secs_f64();
    let file = OpenOptions::new().write(true).create_new(true).open(xcnf)?;
    let mut output = BufWriter::with_capacity(1 << 20, file);
    write_dimacs_xor(&encoding.solver, &mut output)?;
    output.flush()?;
    let xcnf_sha256 = hash_file(xcnf)?;
    let report = json!({
        "schema":"ecc2k130.union_xcnf/v1", "id":id,
        "panel_sha256":hash_file(panel)?, "target":point_json(&q)?,
        "xcnf_sha256":xcnf_sha256, "xcnf_bytes":xcnf.metadata()?.len(),
        "seed_starts":seed_starts,"branch_vars":branch_vars,
        "vars":encoding.solver.n_vars(),"clauses":encoding.solver.n_original_clauses(),
        "xors":encoding.solver.n_xors(),"lowered_xors":lowered_xors,
        "added_clauses":added_clauses,"setup_s":setup_s,
        "total_s":started.elapsed().as_secs_f64()
    });
    write_new(metadata, &report)?;
    eprintln!(
        "id={id} vars={} clauses={} xors={} bytes={} setup_s={setup_s:.3} total_s={:.3}",
        encoding.solver.n_vars(),
        encoding.solver.n_original_clauses(),
        encoding.solver.n_xors(),
        xcnf.metadata()?.len(),
        started.elapsed().as_secs_f64()
    );
    Ok(())
}

fn verify_model(
    panel: &Path,
    id: &str,
    metadata: &Path,
    model: &Path,
    result: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    let started = Instant::now();
    let q = target(panel, id)?;
    let meta: Value = serde_json::from_slice(&std::fs::read(metadata)?)?;
    if meta["schema"] != "ecc2k130.union_xcnf/v1"
        || meta["id"] != id
        || meta["panel_sha256"] != hash_file(panel)?
        || meta["target"] != point_json(&q)?
    {
        return Err("metadata does not bind this coordinate target".into());
    }
    let vars = meta["vars"].as_u64().ok_or("missing variable count")? as usize;
    let mut positives = BTreeSet::new();
    for token in std::fs::read_to_string(model)?.split_whitespace() {
        let variable: usize = token.parse()?;
        if variable == 0 || variable > vars || !positives.insert(variable) {
            return Err("invalid positive model variable".into());
        }
    }
    let starts = meta["seed_starts"]
        .as_array()
        .ok_or("missing seed starts")?;
    let selectors = meta["branch_vars"]
        .as_array()
        .ok_or("missing branch vars")?;
    if starts.len() != 5 || selectors.len() != 5 {
        return Err("wrong input wire count".into());
    }
    let mut seeds: [BigUint; 5] = std::array::from_fn(|_| BigUint::default());
    let mut branches = [false; 5];
    for i in 0..5 {
        let start = starts[i].as_u64().ok_or("invalid seed start")? as usize;
        if start == 0 || start + DEGREE as usize - 1 > vars {
            return Err("seed wire out of range".into());
        }
        for bit in 0..DEGREE {
            if positives.contains(&(start + bit as usize)) {
                seeds[i].set_bit(bit as u64, true);
            }
        }
        if !selectors[i].is_null() {
            let selector = selectors[i].as_u64().ok_or("invalid branch wire")? as usize;
            if selector == 0 || selector > vars {
                return Err("branch wire out of range".into());
            }
            branches[i] = positives.contains(&selector);
        }
    }
    let witness = verify_projected_five_sum_with_adjacent(&q, &seeds, &branches, 5)?;
    let report = if let Some(witness) = witness {
        json!({"schema":"ecc2k130.external_model_replay/v1","id":id,"status":"verified_relation",
            "seeds_hex":seeds.map(|v|format!("{v:x}")),"branches":branches,
            "points":witness.points.iter().map(point_json).collect::<Result<Vec<_>,_>>()?,
            "signed_frobenius_row":witness.signed_frobenius_row.iter().map(|(x,c)|
                json!({"column_x_hex":format!("{x:x}"),"coefficient_hex":format!("{c:x}")})
            ).collect::<Vec<_>>(),"verification_s":started.elapsed().as_secs_f64()})
    } else {
        json!({"schema":"ecc2k130.external_model_replay/v1","id":id,
            "status":"rejected_model","verification_s":started.elapsed().as_secs_f64()})
    };
    write_new(result, &report)
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    match args.as_slice() {
        [_, mode, panel, id, xcnf, meta] if mode == "export" =>
            export(Path::new(panel), id, Path::new(xcnf), Path::new(meta)),
        [_, mode, panel, id, meta, model, result] if mode == "verify-model" =>
            verify_model(Path::new(panel), id, Path::new(meta), Path::new(model), Path::new(result)),
        _ => Err("usage: ecc2k130_union_xcnf export PANEL ID XCNF META | verify-model PANEL ID META MODEL RESULT".into()),
    }
}

fn main() {
    if let Err(error) = run() {
        eprintln!("{error}");
        std::process::exit(1);
    }
}
