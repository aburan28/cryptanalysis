use std::error::Error;
use std::fs;
use std::time::Instant;

use cryptanalysis_suite::cryptanalysis::ic_boundary::PrimePoint;
use cryptanalysis_suite::cryptanalysis::mw_lattice_lift::{target_panel, LatticeCell};
use serde_json::{json, Value};

const P11_D6: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../research/mw_lattice_lift_20261222/inputs/s_11_6.txt"
));
const P47_D12: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../research/mw_lattice_lift_20261222/inputs/s_47_12.txt"
));
const P17_D18: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../research/mw_lattice_lift_20261222/inputs/s_17_18.txt"
));

fn point(point: PrimePoint) -> Value {
    json!([point.x, point.y])
}

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    let middle = values.len() / 2;
    if values.len() % 2 == 0 {
        (values[middle - 1] + values[middle]) / 2.0
    } else {
        values[middle]
    }
}

fn slope(points: &[(f64, f64)]) -> f64 {
    let mean_x = points.iter().map(|point| point.0).sum::<f64>() / points.len() as f64;
    let mean_y = points.iter().map(|point| point.1).sum::<f64>() / points.len() as f64;
    let numerator = points
        .iter()
        .map(|point| (point.0 - mean_x) * (point.1 - mean_y))
        .sum::<f64>();
    let denominator = points
        .iter()
        .map(|point| (point.0 - mean_x) * (point.0 - mean_x))
        .sum::<f64>();
    numerator / denominator
}

fn main() -> Result<(), Box<dyn Error>> {
    let output = std::env::args()
        .nth(1)
        .ok_or("usage: mw_lattice_lift OUTPUT.json")?;
    let mut rows = Vec::new();
    let mut scaling_cells = Vec::new();
    for (p, d, input, discovery_seconds) in [
        (11, 6, P11_D6, 0.0),
        (47, 12, P47_D12, 11.92),
        (17, 18, P17_D18, 38.67),
    ] {
        let setup_start = Instant::now();
        let cell = LatticeCell::from_archived(p, d, input)?;
        let setup_seconds = setup_start.elapsed().as_secs_f64();
        let closure = cell.enumerate(2, None)?;
        if !closure.complete {
            return Err(format!("incomplete lattice closure at p={p} d={d}").into());
        }
        let mut solver_measurements = Vec::new();
        let mut cold_measurements = Vec::new();
        let mut node_measurements = Vec::new();
        for replicate in ["r0", "r1", "r2"] {
            let panel = target_panel(&cell, 2, replicate)?;
            let mut targets = vec![("planted", panel.planted), ("honest", panel.honest)];
            if let Some(negative) = panel.negative {
                targets.push(("negative", negative));
            }
            for (kind, target) in targets {
                cell.validate_target(2, target)?;
                let solve_start = Instant::now();
                let report = cell.enumerate(2, Some(target))?;
                let solver_seconds = solve_start.elapsed().as_secs_f64();
                if !report.complete {
                    return Err(format!("incomplete enumeration at p={p} d={d} {kind}").into());
                }
                for &section in &report.matching_sections {
                    cell.section_certificate(section, 2, target)?;
                }
                if kind == "planted" && !report.matching_sections.contains(&panel.planted_section) {
                    return Err("planted section was not recovered".into());
                }
                if kind == "negative" && !report.matching_sections.is_empty() {
                    return Err("negative control returned a section".into());
                }
                let replay = cell.enumerate(2, Some(target))?;
                if replay != report {
                    return Err("A/A mathematical outputs or counters differ".into());
                }
                solver_measurements.push(solver_seconds);
                cold_measurements.push(discovery_seconds + setup_seconds + solver_seconds);
                node_measurements.push(report.recursion_nodes as f64);
                rows.push(json!({
                    "p": p,
                    "d": d,
                    "t0": 2,
                    "U": cell.unknown_count(),
                    "rank": cell.rank(),
                    "replicate": replicate,
                    "kind": kind,
                    "target": point(target),
                    "planted_section": (kind == "planted").then_some(panel.planted_section),
                    "matching_sections": report.matching_sections,
                    "lattice_determinant": cell.lattice_determinant().to_string(),
                    "setup": cell.setup_costs,
                    "setup_seconds": setup_seconds,
                    "archived_discovery_seconds_reported": discovery_seconds,
                    "discovery_seconds_resolution": (p == 11).then_some("0.01"),
                    "solver_seconds": solver_seconds,
                    "cold_seconds_lower_bound": discovery_seconds + setup_seconds + solver_seconds,
                    "enumeration": report,
                    "certificates": "all matches exact on surface and fibre; full archived sphere closure",
                }));
            }
            if panel.negative.is_none() {
                rows.push(json!({
                    "p": p,
                    "d": d,
                    "t0": 2,
                    "U": cell.unknown_count(),
                    "replicate": replicate,
                    "kind": "negative",
                    "status": "inapplicable_full_affine_coverage",
                }));
            }
            if cell.validate_target(2, panel.invalid).is_ok() {
                return Err("invalid target was accepted".into());
            }
        }
        scaling_cells.push(json!({
            "p": p,
            "d": d,
            "U": cell.unknown_count(),
            "solver_seconds_median": median(solver_measurements),
            "cold_seconds_lower_bound_median": median(cold_measurements),
            "recursion_nodes_median": median(node_measurements),
        }));
    }
    let solver_points: Vec<(f64, f64)> = scaling_cells
        .iter()
        .map(|cell| {
            (
                cell["U"].as_f64().expect("numeric U"),
                cell["solver_seconds_median"]
                    .as_f64()
                    .expect("solver median")
                    .log2(),
            )
        })
        .collect();
    let cold_points: Vec<(f64, f64)> = scaling_cells
        .iter()
        .map(|cell| {
            (
                cell["U"].as_f64().expect("numeric U"),
                cell["cold_seconds_lower_bound_median"]
                    .as_f64()
                    .expect("cold median")
                    .log2(),
            )
        })
        .collect();
    let node_points: Vec<(f64, f64)> = scaling_cells
        .iter()
        .map(|cell| {
            (
                cell["U"].as_f64().expect("numeric U"),
                cell["recursion_nodes_median"]
                    .as_f64()
                    .expect("node median")
                    .log2(),
            )
        })
        .collect();
    let scaling = json!({
        "cells": scaling_cells,
        "solver_ols_log2_seconds_per_unknown": slope(&solver_points),
        "cold_lower_bound_ols_log2_seconds_per_unknown": slope(&cold_points),
        "enumeration_ols_log2_nodes_per_unknown": slope(&node_points),
        "note": "three cells only; cold U=7 discovery has 0.01 s reporting resolution; no bootstrap and no reopening inference",
    });
    let document = json!({
        "schema": "mw-lattice-lift-results/v1",
        "study_id": "mw-lattice-lift-20261222",
        "protocol": "research/mw_lattice_lift_20261222/PROTOCOL.md",
        "seed_manifest": "research/mw_lattice_lift_20261222/seeds.json",
        "threads": 1,
        "scaling": scaling,
        "rows": rows,
        "empirical_status": "[pcc:unverified]",
    });
    fs::write(&output, serde_json::to_string_pretty(&document)? + "\n")?;
    println!("wrote {output}");
    Ok(())
}
