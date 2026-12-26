//! Frozen coordinate-only six-source target generation and bounded query.

use std::{
    fs::OpenOptions,
    io::Write,
    path::Path,
    time::{Duration, Instant},
};

use cryptanalysis_suite::{
    binary_ecc::{BinaryPoint, F2mElement},
    cryptanalysis::{
        cofactor_pullback_six_sat::{
            encode_pullback_six_dual_endpoint, verify_six_pullback_witness, SixPullbackSearch,
        },
        ecc2k130_index_calculus::{curve, DEGREE},
        koblitz_index_calculus::{points_with_x, KoblitzCurve},
    },
};
use num_bigint::BigUint;
use num_traits::One;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

const SEED_MANIFEST_SHA256: &str =
    "7c660f6a9142d7dbe9acb2f35386bb80d7ee680d9ec3500417381ae1de71caeb";
const TAGS: [&str; 2] = ["ecc2k130/weight4-dual/v1/0", "ecc2k130/weight4-dual/v1/1"];

fn point_json(point: &BinaryPoint) -> Result<Value, String> {
    let BinaryPoint::Affine { x, y } = point else {
        return Err("unexpected identity target".into());
    };
    Ok(json!({"x_hex":format!("{:x}",x.to_biguint()),
              "y_hex":format!("{:x}",y.to_biguint())}))
}

fn generated_target(curve: &KoblitzCurve, index: usize) -> Result<(u64, BinaryPoint), String> {
    let tag = TAGS.get(index).ok_or("invalid target index")?;
    let mask = (BigUint::one() << DEGREE) - BigUint::one();
    for counter in 0..100_000u64 {
        let message = format!("{tag}/{counter}");
        let digest = Sha256::digest(message.as_bytes());
        let x_bits = BigUint::from_bytes_le(&digest) & &mask;
        let x = F2mElement::from_biguint(&x_bits, DEGREE);
        let lift = points_with_x(&curve.curve, &x)
            .into_iter()
            .min_by_key(|point| match point {
                BinaryPoint::Affine { y, .. } => y.to_biguint(),
                BinaryPoint::Infinity => BigUint::default(),
            });
        if let Some(point) = lift {
            let target = curve.mul(&point, &BigUint::from(4u8));
            if target != BinaryPoint::Infinity
                && curve.mul(&target, &curve.subgroup_order) == BinaryPoint::Infinity
            {
                return Ok((counter, target));
            }
        }
    }
    Err("target hash-to-curve counter cap exhausted".into())
}

fn write_new(path: &Path, value: &Value) -> Result<(), Box<dyn std::error::Error>> {
    let mut file = OpenOptions::new().write(true).create_new(true).open(path)?;
    serde_json::to_writer_pretty(&mut file, value)?;
    file.write_all(b"\n")?;
    file.sync_all()?;
    Ok(())
}

fn panel(path: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let started = Instant::now();
    let kc = curve()?;
    let mut targets = Vec::new();
    for index in 0..2 {
        let (counter, point) = generated_target(&kc, index)?;
        let mut entry = point_json(&point)?;
        entry["id"] = json!(format!("blind-{index}"));
        entry["tag"] = json!(TAGS[index]);
        entry["hash_counter"] = json!(counter);
        targets.push(entry);
    }
    let report = json!({
        "schema":"ecc2k130.weight4_dual_panel/v1",
        "seed_manifest_sha256":SEED_MANIFEST_SHA256,
        "generator":"SHA-256(tag/counter), low 131 bits little-endian, first rational canonical lift, [4] projection",
        "targets":targets,
        "generation_s":started.elapsed().as_secs_f64(),
    });
    write_new(path, &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn query(
    panel_path: &Path,
    target_id: &str,
    branch: usize,
    result_path: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    let started = Instant::now();
    let panel_bytes = std::fs::read(panel_path)?;
    let panel_hash = format!("{:x}", Sha256::digest(&panel_bytes));
    let panel: Value = serde_json::from_slice(&panel_bytes)?;
    if panel["schema"] != "ecc2k130.weight4_dual_panel/v1"
        || panel["seed_manifest_sha256"] != SEED_MANIFEST_SHA256
        || panel["targets"]
            .as_array()
            .is_none_or(|entries| entries.len() != 2)
    {
        return Err("invalid frozen six-source panel".into());
    }
    let index = match target_id {
        "blind-0" => 0,
        "blind-1" => 1,
        _ => return Err("unknown six-source target ID".into()),
    };
    if branch >= 4 {
        return Err("invalid torsion branch".into());
    }
    let kc = curve()?;
    for i in 0..2 {
        let (counter, target) = generated_target(&kc, i)?;
        let entry = &panel["targets"][i];
        if entry["id"] != format!("blind-{i}")
            || entry["tag"] != TAGS[i]
            || entry["hash_counter"] != counter
            || entry["x_hex"] != point_json(&target)?["x_hex"]
            || entry["y_hex"] != point_json(&target)?["y_hex"]
        {
            return Err("panel target does not replay frozen hash stream".into());
        }
    }
    let (_, target) = generated_target(&kc, index)?;
    let mut encoding = encode_pullback_six_dual_endpoint(&kc, &target, branch, 4)?;
    let (lowered_xors, added_clauses) = encoding.solver.lower_short_xors_to_cnf(4)?;
    encoding.solver.set_xor_local_propagation();
    encoding.solver.enable_telemetry(Duration::from_secs(1));
    let setup_s = started.elapsed().as_secs_f64();
    let vars = encoding.solver.n_vars();
    let clauses = encoding.solver.n_original_clauses();
    let xors = encoding.solver.n_xors();
    eprintln!("{target_id} branch={branch} setup_s={setup_s:.6} vars={vars} clauses={clauses} xors={xors}");
    encoding.solver.conflict_budget = 1_000_000;
    let search_started = Instant::now();
    let (found, root_stats) = encoding.solve_verified_target_root_unary(&kc, 1)?;
    let search_s = search_started.elapsed().as_secs_f64();
    let mut report = json!({
        "schema":"ecc2k130.weight4_dual_query/v1",
        "panel_sha256":panel_hash,"target_id":target_id,"branch":branch,
        "vars":vars,"clauses":clauses,"xors":xors,
        "lowered_xors":lowered_xors,"added_clauses":added_clauses,
        "setup_s":setup_s,"search_s":search_s,
        "conflict_budget":1_000_000,"conflicts":encoding.solver.conflicts(),
        "solver_stats":format!("{:?}",encoding.solver.stats),
        "first_root_activations":root_stats.first_activations,
        "first_finite_pairs":root_stats.first_finite_pairs,
        "unary_checks":root_stats.unary_checks,
        "unary_blocks":root_stats.unary_blocks,
        "first_root_rootless":root_stats.first_rootless,
        "first_root_guarded_clauses":root_stats.first_guarded_clauses,
        "target_root_activations":root_stats.activations,
        "target_root_rootless":root_stats.rootless,
        "target_root_guarded_clauses":root_stats.guarded_clauses,
        "target_root_group_ns":root_stats.group_ns,
    });
    match found {
        SixPullbackSearch::Witness(witness) => {
            let replay_started = Instant::now();
            let replay = verify_six_pullback_witness(&kc, &target, branch, &witness.seeds, 4)?
                .ok_or("accepted witness failed standalone replay")?;
            if replay.signed_frobenius_row != witness.signed_frobenius_row {
                return Err("accepted signed row changed on replay".into());
            }
            report["status"] = json!("verified_witness");
            report["replay_s"] = json!(replay_started.elapsed().as_secs_f64());
            report["seeds_hex"] = json!(witness.seeds.map(|seed| format!("{seed:x}")));
            report["row"] =
                json!(witness.signed_frobenius_row.iter().map(|(x,c)|
                json!({"x_hex":format!("{x:x}"),"coefficient_hex":format!("{c:x}")}))
                .collect::<Vec<_>>());
        }
        SixPullbackSearch::Unsat => report["status"] = json!("unsat"),
        SixPullbackSearch::Unknown => report["status"] = json!("unknown"),
        SixPullbackSearch::Rejected => report["status"] = json!("rejected_sat"),
    }
    report["total_s"] = json!(started.elapsed().as_secs_f64());
    write_new(result_path, &report)?;
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    match args.as_slice() {
        [_, mode, output] if mode == "panel" => panel(Path::new(output)),
        [_, mode, input, target_id, branch, output] if mode == "query" => query(
            Path::new(input),
            target_id,
            branch.parse()?,
            Path::new(output),
        ),
        _ => Err(
            "usage: ecc2k130_weight4_dual panel OUT | query PANEL blind-{0,1} BRANCH OUT".into(),
        ),
    }
}
