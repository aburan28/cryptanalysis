//! Frozen coordinate-only ordinary-target panel and masked two-arm query.

use std::{collections::BTreeSet, fs::OpenOptions, io::Write, path::Path, time::Instant};

use cryptanalysis_suite::{
    binary_ecc::{BinaryPoint, F2mElement},
    cryptanalysis::{
        binary_semaev_s6::verify_projected_five_sum_with_adjacent,
        ecc2k130_index_calculus::{curve, DEGREE},
        projected_five_union_sat::{
            encode_projected_five_union_s3_correlated_source,
            encode_projected_five_union_s3_lazy_first_bridge,
            encode_projected_five_union_s3_lazy_three_leaf_bridge,
            encode_projected_five_union_s3_masked,
            encode_projected_five_union_s3_masked_karatsuba128,
            encode_projected_five_union_s3_target_root_bridge, UnionFiveSearch,
        },
    },
};
use num_bigint::BigUint;
use num_traits::Zero;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};

const DOMAIN: &str = "ECC2K130-ADJ2-ORDINARY-20261225-v1:";
const PANEL_SHA256: &str = "1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a";

fn hex(value: &str) -> Result<BigUint, String> {
    BigUint::parse_bytes(value.as_bytes(), 16).ok_or_else(|| "invalid hex coordinate".into())
}

fn point(record: &Value) -> Result<BinaryPoint, String> {
    let x = hex(record["x_hex"].as_str().ok_or("missing x_hex")?)?;
    let y = hex(record["y_hex"].as_str().ok_or("missing y_hex")?)?;
    if x.bits() > u64::from(DEGREE) || y.bits() > u64::from(DEGREE) {
        return Err("coordinate exceeds field degree".into());
    }
    Ok(BinaryPoint::Affine {
        x: F2mElement::from_biguint(&x, DEGREE),
        y: F2mElement::from_biguint(&y, DEGREE),
    })
}

fn point_json(point: &BinaryPoint) -> Result<Value, String> {
    let BinaryPoint::Affine { x, y } = point else {
        return Err("unexpected identity point".into());
    };
    Ok(json!({"x_hex": format!("{:x}", x.to_biguint()), "y_hex": format!("{:x}", y.to_biguint())}))
}

fn write_new(path: &Path, value: &Value) -> Result<(), Box<dyn std::error::Error>> {
    let mut file = OpenOptions::new().write(true).create_new(true).open(path)?;
    serde_json::to_writer_pretty(&mut file, value)?;
    file.write_all(b"\n")?;
    file.sync_all()?;
    Ok(())
}

fn selected(path: &Path, id: &str) -> Result<Value, Box<dyn std::error::Error>> {
    let panel: Value = serde_json::from_slice(&std::fs::read(path)?)?;
    if panel["schema"] != "ecc2k130.two_arm_ordinary/v1" {
        return Err("wrong panel schema".into());
    }
    let targets = panel["targets"].as_array().ok_or("missing targets")?;
    if targets.len() != 4 {
        return Err("panel must contain four targets".into());
    }
    let rows: Vec<_> = targets.iter().filter(|v| v["id"] == id).collect();
    if rows.len() != 1 {
        return Err("target ID not unique in panel".into());
    }
    Ok(rows[0].clone())
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() == 3 && args[1] == "generate" {
        let kc = curve()?;
        let mut targets = Vec::new();
        let mut seen_scalars = BTreeSet::new();
        for i in 0..4 {
            let digest = Sha256::digest(format!("{DOMAIN}{i}").as_bytes());
            let mut scalar = BigUint::from_bytes_be(&digest) % &kc.subgroup_order;
            if scalar.is_zero() {
                scalar = BigUint::from(1u8);
            }
            if !seen_scalars.insert(scalar.clone()) {
                return Err("duplicate scalar".into());
            }
            let q = kc.mul(kc.generator(), &scalar);
            let mut record = point_json(&q)?;
            record["id"] = json!(format!("blind-{i}"));
            targets.push(record);
        }
        write_new(
            Path::new(&args[2]),
            &json!({"schema":"ecc2k130.two_arm_ordinary/v1","targets":targets}),
        )?;
        return Ok(());
    }
    if args.len() != 5
        || (args[1] != "query"
            && args[1] != "query-mixed"
            && args[1] != "query-correlated"
            && args[1] != "query-correlated-telemetry"
            && args[1] != "query-correlated-event"
            && args[1] != "query-lazy-bridge"
            && args[1] != "query-three-leaf"
            && args[1] != "query-three-leaf-telemetry"
            && args[1] != "query-three-leaf-batch32"
            && args[1] != "query-target-root-bridge"
            && args[1] != "query-target-root-tiered"
            && args[1] != "query-target-root-leaf"
            && args[1] != "verify")
    {
        return Err("usage: ecc2k130_two_arm_ordinary generate PANEL | query|query-mixed|query-correlated|query-correlated-telemetry|query-correlated-event|query-lazy-bridge|query-three-leaf|query-three-leaf-telemetry|query-three-leaf-batch32|query-target-root-bridge|query-target-root-tiered|query-target-root-leaf PANEL ID RESULT | verify PANEL ID RESULT".into());
    }
    let started = Instant::now();
    let correlated = matches!(
        args[1].as_str(),
        "query-correlated" | "query-correlated-telemetry" | "query-correlated-event"
    );
    let event_xor = args[1] == "query-correlated-event";
    if correlated {
        let digest = format!("{:x}", Sha256::digest(std::fs::read(&args[2])?));
        if digest != PANEL_SHA256 {
            return Err("correlated query panel hash differs from frozen panel".into());
        }
    }
    let target = point(&selected(Path::new(&args[2]), &args[3])?)?;
    let kc = curve()?;
    if !kc.curve.is_on_curve(&target)
        || kc.mul(&target, &kc.subgroup_order) != BinaryPoint::Infinity
    {
        return Err("target is outside the prime subgroup".into());
    }
    if args[1] == "verify" {
        let report: Value = serde_json::from_slice(&std::fs::read(&args[4])?)?;
        if report["status"] != "verified_relation" || report["id"] != args[3] {
            return Err("report is not a relation for this target".into());
        }
        let seeds: [BigUint; 5] = report["seeds_hex"]
            .as_array()
            .ok_or("missing seeds")?
            .iter()
            .map(|v| hex(v.as_str().unwrap_or("")))
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "wrong seed count")?;
        let branches: [bool; 5] = report["branches"]
            .as_array()
            .ok_or("missing branches")?
            .iter()
            .map(|v| v.as_bool().ok_or("invalid branch"))
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "wrong branch count")?;
        let witness = verify_projected_five_sum_with_adjacent(&target, &seeds, &branches, 5)?
            .ok_or("exact replay failed")?;
        let row = row_json(&witness.signed_frobenius_row);
        let points = witness
            .points
            .iter()
            .map(point_json)
            .collect::<Result<Vec<_>, _>>()?;
        if report["signed_frobenius_row"] != row || report["points"] != json!(points) {
            return Err("row or points differ from replay".into());
        }
        write_new(
            Path::new(&args[4])
                .with_extension("verification.json")
                .as_path(),
            &json!({"id":args[3],"status":"verified","verification_s":started.elapsed().as_secs_f64()}),
        )?;
        return Ok(());
    }
    let mixed = args[1] == "query-mixed";
    let lazy = args[1] == "query-lazy-bridge";
    let leaf_filter = args[1] == "query-target-root-leaf";
    let tiered = args[1] == "query-target-root-tiered" || leaf_filter;
    let target_root = args[1] == "query-target-root-bridge" || tiered;
    let batch32 = args[1] == "query-three-leaf-batch32" || target_root;
    let telemetry = args[1] == "query-three-leaf-telemetry"
        || args[1] == "query-correlated-telemetry"
        || event_xor
        || batch32;
    let three_leaf = args[1] == "query-three-leaf" || telemetry;
    let mut encoding = if correlated {
        encode_projected_five_union_s3_correlated_source(
            &kc,
            &target,
            5,
            [false, true, false, true, false],
        )?
    } else if target_root {
        encode_projected_five_union_s3_target_root_bridge(
            &kc,
            &target,
            5,
            [false, true, false, true, false],
        )?
    } else if three_leaf {
        encode_projected_five_union_s3_lazy_three_leaf_bridge(
            &kc,
            &target,
            5,
            [false, true, false, true, false],
        )?
    } else if lazy {
        encode_projected_five_union_s3_lazy_first_bridge(
            &kc,
            &target,
            5,
            [false, true, false, true, false],
        )?
    } else if mixed {
        encode_projected_five_union_s3_masked_karatsuba128(
            &kc,
            &target,
            5,
            [false, true, false, true, false],
        )?
    } else {
        encode_projected_five_union_s3_masked(&kc, &target, 5, [false, true, false, true, false])?
    };
    let conversion_started = Instant::now();
    let converted = if correlated || mixed || lazy || three_leaf || target_root {
        Some(encoding.solver.lower_short_xors_to_cnf(4)?)
    } else {
        None
    };
    if event_xor {
        encoding.solver.set_xor_local_propagation();
    }
    let conversion_s = conversion_started.elapsed().as_secs_f64();
    let setup_s = started.elapsed().as_secs_f64();
    let vars = encoding.solver.n_vars();
    let clauses = encoding.solver.n_original_clauses();
    let xors = encoding.solver.n_xors();
    eprintln!(
        "id={} setup_s={setup_s:.6} vars={vars} clauses={clauses} xors={xors}",
        args[3]
    );
    if let Some((lowered_xors, added_clauses)) = converted {
        eprintln!(
            "id={} lowered_xors={lowered_xors} added_clauses={added_clauses} conversion_s={conversion_s:.6}",
            args[3]
        );
    }
    encoding.solver.conflict_budget = 100;
    if batch32 {
        encoding.solver.set_xor_decision_batch(32);
    }
    if telemetry {
        encoding
            .solver
            .enable_telemetry(std::time::Duration::from_secs(1));
    }
    let (solved, lazy_stats) = if leaf_filter {
        let (result, stats) = encoding.solve_verified_target_root_leaf_filtered(&kc, 1)?;
        (result, Some(stats))
    } else if tiered {
        let (result, stats) = encoding.solve_verified_target_root_tiered(&kc, 1)?;
        (result, Some(stats))
    } else if target_root {
        let (result, stats) = encoding.solve_verified_target_root_bridge(&kc, 1)?;
        (result, Some(stats))
    } else if three_leaf {
        let (result, stats) = encoding.solve_verified_lazy_three_leaf_bridge(&kc, 1)?;
        (result, Some(stats))
    } else if lazy {
        let (result, stats) = encoding.solve_verified_lazy_first_bridge(&kc, 1)?;
        (result, Some(stats))
    } else {
        (encoding.solve_verified(1)?, None)
    };
    eprintln!("id={} solver_stats={:?}", args[3], encoding.solver.stats);
    let mut report = json!({"schema":"ecc2k130.two_arm_query/v1","id":args[3],"setup_s":setup_s,"total_s":started.elapsed().as_secs_f64(),"vars":vars,"clauses":clauses,"xors":xors});
    if let Some((lowered_xors, added_clauses)) = converted {
        report["encoding"] = json!(if event_xor {
            "correlated_frobenius_source_event_xor4"
        } else if correlated {
            "correlated_frobenius_source_karatsuba128_mixed_xor4"
        } else if leaf_filter {
            "target_root_leaf_rationality_tiered_three_leaf_karatsuba128_mixed_xor4_batch32"
        } else if tiered {
            "target_root_tiered_three_leaf_karatsuba128_mixed_xor4_batch32"
        } else if target_root {
            "target_root_three_leaf_karatsuba128_mixed_xor4_batch32"
        } else if batch32 {
            "lazy_three_leaf_karatsuba128_mixed_xor4_batch32"
        } else if telemetry {
            "lazy_three_leaf_karatsuba128_mixed_xor4_telemetry"
        } else if three_leaf {
            "lazy_three_leaf_karatsuba128_mixed_xor4"
        } else if lazy {
            "lazy_first_bridge_karatsuba128_mixed_xor4"
        } else {
            "karatsuba128_mixed_xor4"
        });
        report["lowered_xors"] = json!(lowered_xors);
        report["added_clauses"] = json!(added_clauses);
        report["conversion_s"] = json!(conversion_s);
    }
    if let Some(stats) = lazy_stats {
        report["theory"] = json!({
            "activations":stats.activations,
            "target_activations":stats.target_activations,
            "target_roots":stats.target_roots,
            "leaf_checks":stats.leaf_checks,
            "blocked_leaves":stats.blocked_leaves,
            "leaf_guarded_clauses":stats.leaf_guarded_clauses,
            "blocked_pairs":stats.blocked_pairs,
            "guarded_clauses":stats.guarded_clauses,
            "group_ns":stats.group_ns
        });
        report["solver_stats"] = json!({
            "decisions":encoding.solver.stats.decisions,
            "conflicts":encoding.solver.stats.conflicts,
            "xor_passes":encoding.solver.stats.xor_passes,
            "xor_row_ops":encoding.solver.stats.xor_row_ops,
            "xor_row_scans":encoding.solver.stats.xor_row_scans,
            "ns_propagate_xors":encoding.solver.stats.ns_propagate_xors,
            "ns_propagate_clauses":encoding.solver.stats.ns_propagate_clauses
        });
    }
    match solved {
        UnionFiveSearch::Unsat => report["status"] = json!("unsat"),
        UnionFiveSearch::Exhausted => report["status"] = json!("unknown_or_rejected"),
        UnionFiveSearch::Witness(witness) => {
            report["status"] = json!("verified_relation");
            report["seeds_hex"] = json!(encoding.seed_coordinates().map(|v| format!("{v:x}")));
            report["branches"] = json!(encoding.adjacent_branches());
            report["points"] = json!(witness
                .points
                .iter()
                .map(point_json)
                .collect::<Result<Vec<_>, _>>()?);
            report["signed_frobenius_row"] = row_json(&witness.signed_frobenius_row);
        }
    }
    write_new(Path::new(&args[4]), &report)?;
    Ok(())
}

fn row_json(row: &[(BigUint, BigUint)]) -> Value {
    json!(row
        .iter()
        .map(|(x, c)| json!({"column_x_hex":format!("{x:x}"),"coefficient_hex":format!("{c:x}")}))
        .collect::<Vec<_>>())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("{error}");
        std::process::exit(1);
    }
}
