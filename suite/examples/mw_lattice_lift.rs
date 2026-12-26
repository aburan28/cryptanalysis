use std::collections::BTreeMap;
use std::error::Error;
use std::fs;
use std::time::Instant;

use cryptanalysis_suite::cryptanalysis::ic_boundary::PrimePoint;
use cryptanalysis_suite::cryptanalysis::mw_lattice_lift::{
    discover_integral_sections, first_mutation_control, target_panel, LatticeCell, SplitMix64,
    TargetPanel,
};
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

#[derive(Clone)]
struct PanelMeta {
    replicate: &'static str,
    panel: TargetPanel,
    planted_repeat: Option<&'static str>,
    honest_repeat: Option<&'static str>,
    independent: bool,
}

struct CellAnalysis {
    u: usize,
    replicates: Vec<&'static str>,
    cold: BTreeMap<&'static str, Vec<f64>>,
    summary: Value,
}

fn point(point: PrimePoint) -> Value {
    json!([point.x, point.y])
}

fn median(mut values: Vec<f64>) -> f64 {
    assert!(!values.is_empty());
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

fn repeat_key(kind: &str, target: PrimePoint) -> String {
    format!("{kind}:{}:{}", target.x, target.y)
}

fn coordinates(cell: &LatticeCell, matching: &[usize]) -> Vec<Vec<String>> {
    matching
        .iter()
        .map(|&index| {
            cell.root_coordinates[index]
                .iter()
                .map(ToString::to_string)
                .collect()
        })
        .collect()
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut arguments = std::env::args().skip(1);
    let output = arguments
        .next()
        .ok_or("usage: mw_lattice_lift OUTPUT.json CHECKPOINT_RECEIPT")?;
    let checkpoint_receipt = arguments
        .next()
        .ok_or("the exact successful Git checkpoint receipt is required")?;
    let replicates = ["r0", "r1", "r2", "r3", "r4", "r5", "r6", "r7"];
    let mut rows = Vec::new();
    let mut analyses = Vec::new();

    for (p, d, input, archived_discovery) in [
        (11, 6, P11_D6, 0.0),
        (47, 12, P47_D12, 11.92),
        (17, 18, P17_D18, 38.67),
    ] {
        let (discovery_seconds, discovery_candidates, discovery_source) = if p == 11 {
            let start = Instant::now();
            let discovered = discover_integral_sections(p, d)?;
            let elapsed = start.elapsed().as_secs_f64();
            let archived = LatticeCell::from_archived(p, d, input)?;
            if discovered.sections.len() != archived.sections.len()
                || !archived
                    .sections
                    .iter()
                    .all(|section| discovered.sections.contains(section))
            {
                return Err("fresh U=7 discovery differs from the archived section set".into());
            }
            (
                elapsed,
                discovered.candidates_tested,
                "fresh Rust exhaustive polynomial-X discovery",
            )
        } else {
            (archived_discovery, 0, "archived SA-23 exhaustive discovery")
        };

        let setup_start = Instant::now();
        let cell = LatticeCell::from_archived(p, d, input)?;
        let setup_seconds = setup_start.elapsed().as_secs_f64();
        let closure_start = Instant::now();
        let closure = cell.enumerate(2, None)?;
        let closure_seconds = closure_start.elapsed().as_secs_f64();
        if !closure.complete {
            return Err(format!("incomplete lattice closure at p={p} d={d}").into());
        }

        let mut seen: BTreeMap<String, &'static str> = BTreeMap::new();
        let mut selected = Vec::new();
        let mut metas = Vec::new();
        for replicate in replicates {
            let panel = target_panel(&cell, 2, replicate)?;
            let planted_repeat = seen.get(&repeat_key("planted", panel.planted)).copied();
            let honest_repeat = seen.get(&repeat_key("honest", panel.honest)).copied();
            let independent =
                selected.len() < 3 && planted_repeat.is_none() && honest_repeat.is_none();
            if independent {
                selected.push(replicate);
            }
            seen.entry(repeat_key("planted", panel.planted))
                .or_insert(replicate);
            seen.entry(repeat_key("honest", panel.honest))
                .or_insert(replicate);
            metas.push(PanelMeta {
                replicate,
                panel,
                planted_repeat,
                honest_repeat,
                independent,
            });
        }
        if selected.len() != 3 {
            return Err(format!("fewer than three independent replicates at p={p} d={d}").into());
        }

        let mut cold: BTreeMap<&'static str, Vec<f64>> = BTreeMap::new();
        let mut solver: BTreeMap<&'static str, Vec<f64>> = BTreeMap::new();
        let mut nodes: BTreeMap<&'static str, Vec<f64>> = BTreeMap::new();
        for replicate in &selected {
            cold.insert(replicate, Vec::new());
            solver.insert(replicate, Vec::new());
            nodes.insert(replicate, Vec::new());
        }

        let mut negative_first_seen: Option<&'static str> = None;
        for meta in &metas {
            let mut targets = vec![
                ("planted", meta.panel.planted, meta.planted_repeat),
                ("honest", meta.panel.honest, meta.honest_repeat),
            ];
            if let Some(negative) = meta.panel.negative {
                targets.push(("negative", negative, negative_first_seen));
            }
            for (kind, target, repeat_of) in targets {
                cell.validate_target(2, target)?;
                let sampling_class = if repeat_of.is_some() {
                    "repeatability"
                } else if meta.independent && kind != "negative" {
                    "independent"
                } else {
                    "reserve"
                };
                let analysis_independent = meta.independent && kind != "negative";
                let mut canonical = None;
                for arm in ["aa", "structured", "structured_replay"] {
                    let solve_start = Instant::now();
                    let mut report = cell.enumerate(2, Some(target))?;
                    if kind == "planted"
                        && !report
                            .matching_sections
                            .contains(&meta.panel.planted_section)
                    {
                        return Err("planted section was not recovered".into());
                    }
                    if kind == "negative" && !report.matching_sections.is_empty() {
                        return Err("negative control returned a section".into());
                    }
                    cell.certify_matches(2, target, &mut report)?;
                    let solver_seconds = solve_start.elapsed().as_secs_f64();
                    if !report.complete {
                        return Err(format!("incomplete enumeration at p={p} d={d} {kind}").into());
                    }
                    if let Some(reference) = &canonical {
                        if reference != &report {
                            return Err(
                                "A/A arms differ in mathematical outputs or counters".into()
                            );
                        }
                    } else {
                        canonical = Some(report.clone());
                    }
                    let complete_cold =
                        discovery_seconds + setup_seconds + closure_seconds + solver_seconds;
                    if arm == "structured" && analysis_independent {
                        cold.entry(meta.replicate).or_default().push(complete_cold);
                        solver
                            .entry(meta.replicate)
                            .or_default()
                            .push(solver_seconds);
                        nodes
                            .entry(meta.replicate)
                            .or_default()
                            .push(report.recursion_nodes as f64);
                    }
                    rows.push(json!({
                        "p": p,
                        "d": d,
                        "t0": 2,
                        "U": cell.unknown_count(),
                        "rank": cell.rank(),
                        "replicate": meta.replicate,
                        "arm": arm,
                        "kind": kind,
                        "sampling_class": sampling_class,
                        "analysis_independent": analysis_independent,
                        "repeat_of": repeat_of,
                        "target": point(target),
                        "planted_section": (kind == "planted").then_some(meta.panel.planted_section),
                        "matching_sections": report.matching_sections,
                        "matching_lattice_coordinates": coordinates(&cell, &report.matching_sections),
                        "lattice_determinant": cell.lattice_determinant().to_string(),
                        "setup": cell.setup_costs,
                        "setup_seconds": setup_seconds,
                        "closure_seconds": closure_seconds,
                        "closure_enumeration": closure,
                        "discovery_seconds": discovery_seconds,
                        "discovery_candidates": discovery_candidates,
                        "discovery_source": discovery_source,
                        "solver_seconds_including_output_certificates": solver_seconds,
                        "complete_cold_seconds": complete_cold,
                        "enumeration": report,
                        "counter_semantics": {
                            "output_certificate_operations_per_match": 14,
                            "breakdown": "8 Poly::mul calls + 2 degree checks + 2 fibre evaluations + 1 fibre membership check + 1 surface identity check",
                            "fibre_group_operations": "0: direct affine evaluation uses no group addition"
                        }
                    }));
                }
            }

            if meta.panel.negative.is_none() {
                rows.push(json!({
                    "p": p,
                    "d": d,
                    "t0": 2,
                    "U": cell.unknown_count(),
                    "replicate": meta.replicate,
                    "arm": "control",
                    "kind": "negative",
                    "sampling_class": "control",
                    "analysis_independent": false,
                    "repeat_of": negative_first_seen,
                    "status": "inapplicable_full_affine_coverage",
                    "literal_kill_clause_triggered": true,
                    "reason": "every affine fibre point lifts; the required non-liftable negative cannot be constructed"
                }));
            }
            if meta.panel.negative.is_some() && negative_first_seen.is_none() {
                negative_first_seen = Some(meta.replicate);
            }

            let rejected = cell.validate_target(2, meta.panel.invalid).is_err();
            if !rejected {
                return Err("invalid target was accepted".into());
            }
            rows.push(json!({
                "p": p,
                "d": d,
                "t0": 2,
                "U": cell.unknown_count(),
                "replicate": meta.replicate,
                "arm": "control",
                "kind": "invalid_target",
                "sampling_class": "control",
                "analysis_independent": false,
                "source_honest_target": point(meta.panel.honest),
                "source_honest_affine_index": meta.panel.honest_affine_index,
                "target": point(meta.panel.invalid),
                "derived_invalid_affine_index": meta.panel.invalid_affine_index,
                "rejected": rejected,
            }));
        }

        let mutation = first_mutation_control(&cell)?;
        rows.push(json!({
            "p": p,
            "d": d,
            "t0": 2,
            "U": cell.unknown_count(),
            "replicate": "control",
            "arm": "control",
            "kind": "mutated_section",
            "sampling_class": "control",
            "analysis_independent": false,
            "mutation": mutation,
        }));

        let selected_cold: Vec<f64> = cold.values().flatten().copied().collect();
        let selected_solver: Vec<f64> = solver.values().flatten().copied().collect();
        let selected_nodes: Vec<f64> = nodes.values().flatten().copied().collect();
        let summary = json!({
            "p": p,
            "d": d,
            "U": cell.unknown_count(),
            "independent_replicates": selected,
            "complete_cold_seconds_median": median(selected_cold),
            "solver_seconds_median": median(selected_solver),
            "recursion_nodes_median": median(selected_nodes),
            "discovery_seconds": discovery_seconds,
            "setup_seconds": setup_seconds,
            "closure_seconds": closure_seconds,
        });
        analyses.push(CellAnalysis {
            u: cell.unknown_count(),
            replicates: selected,
            cold,
            summary,
        });
    }

    let cold_points: Vec<(f64, f64)> = analyses
        .iter()
        .map(|cell| {
            (
                cell.u as f64,
                cell.summary["complete_cold_seconds_median"]
                    .as_f64()
                    .expect("cold median")
                    .log2(),
            )
        })
        .collect();
    let solver_points: Vec<(f64, f64)> = analyses
        .iter()
        .map(|cell| {
            (
                cell.u as f64,
                cell.summary["solver_seconds_median"]
                    .as_f64()
                    .expect("solver median")
                    .log2(),
            )
        })
        .collect();
    let node_points: Vec<(f64, f64)> = analyses
        .iter()
        .map(|cell| {
            (
                cell.u as f64,
                cell.summary["recursion_nodes_median"]
                    .as_f64()
                    .expect("node median")
                    .log2(),
            )
        })
        .collect();
    let cold_slope = slope(&cold_points);
    let solver_slope = slope(&solver_points);
    let node_slope = slope(&node_points);

    let mut bootstrap_rng = SplitMix64::from_label(
        "mw-lattice-lift-20261222-complete-v2/analysis/bootstrap/cluster-r0-r7",
    );
    let mut bootstrap_slopes = Vec::with_capacity(2000);
    for _ in 0..2000 {
        let points: Vec<(f64, f64)> = analyses
            .iter()
            .map(|cell| {
                let mut values = Vec::new();
                for _ in 0..3 {
                    let index = bootstrap_rng.bounded(3) as usize;
                    let replicate = cell.replicates[index];
                    values.extend_from_slice(&cell.cold[replicate]);
                }
                (cell.u as f64, median(values).log2())
            })
            .collect();
        bootstrap_slopes.push(slope(&points));
    }
    bootstrap_slopes.sort_by(f64::total_cmp);
    let bootstrap_low = bootstrap_slopes[49];
    let bootstrap_high = bootstrap_slopes[1949];
    let cold_gate = if cold_slope < 1.2 && bootstrap_high < 1.2 {
        "COLD_SLOPE_BELOW_1_2"
    } else if cold_slope >= 1.2 && bootstrap_low >= 1.2 {
        "COLD_SLOPE_AT_OR_ABOVE_1_2"
    } else {
        "UNDECIDED"
    };
    let caps_proxy = (5.0 / 12.0) * cold_slope;
    let scaling = json!({
        "cells": analyses.iter().map(|cell| &cell.summary).collect::<Vec<_>>(),
        "enumeration_ols_log2_nodes_per_unknown": node_slope,
        "solver_ols_log2_seconds_per_unknown": solver_slope,
        "complete_cold_ols_log2_seconds_per_unknown": cold_slope,
        "complete_cold_bootstrap_95_interval": [bootstrap_low, bootstrap_high],
        "complete_cold_gate": cold_gate,
        "literal_u17_negative_control_kill_clause_triggered": true,
        "caps_conversion_of_three_cell_fit_proxy": caps_proxy,
        "proxy_warning": "three-cell fit only; not an asymptotic exponent bound; no growing-d rank/section-count/complete-cost argument",
    });
    let document = json!({
        "schema": "mw-lattice-lift-results/v2",
        "study_id": "mw-lattice-lift-20261222-complete-v2",
        "protocol": "research/mw_lattice_lift_20261222/AMENDMENT-20261222.md",
        "seed_manifest": "research/mw_lattice_lift_20261222/seeds-complete-v2.json",
        "threads": 1,
        "checkpoint": {
            "push_command": "CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push",
            "gate_command": "CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate",
            "receipt": checkpoint_receipt,
            "transport": "git",
        },
        "scaling": scaling,
        "rows": rows,
        "empirical_status": "[pcc:unverified]",
    });
    fs::write(&output, serde_json::to_string_pretty(&document)? + "\n")?;
    println!("wrote {output}");
    Ok(())
}
