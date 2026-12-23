use cryptanalysis_suite::cryptanalysis::semaev_cp_evaluator::{
    development_instances, evaluate, held_out_instances, independent_group_replay, EvalOutput,
    EvaluatorArm, PublicInstance,
};
use serde_json::{json, Value};
use std::collections::BTreeMap;

fn arm_json(output: &EvalOutput) -> Value {
    json!({
        "complete": output.complete,
        "errors": output.errors,
        "work": output.work,
        "charged_work": output.work.charged_work(),
        "logical_retained_bytes": output.work.logical_retained_bytes(),
        "relations": output.relation_records(),
    })
}

fn run_cell(name: String, instance: PublicInstance) -> Value {
    let mut outputs = BTreeMap::new();
    let mut relations = BTreeMap::new();
    let mut errors = Vec::new();
    for arm in EvaluatorArm::ALL {
        match evaluate(&instance, arm) {
            Ok(output) => {
                if let Err(error) = independent_group_replay(&instance, &output.relations) {
                    errors.push(format!("{} replay: {error}", arm.name()));
                }
                relations.insert(arm.name(), output.relations.clone());
                outputs.insert(arm.name(), arm_json(&output));
            }
            Err(error) => {
                errors.push(format!("{}: {error}", arm.name()));
                outputs.insert(arm.name(), json!({"complete": false, "errors": [error]}));
            }
        }
    }
    let direct = relations.get("direct_grid");
    let exact_outputs = direct.is_some()
        && relations.len() == EvaluatorArm::ALL.len()
        && relations.iter().all(|(arm, map)| {
            Some(map) == direct
                && (*arm != "expanded_f4" || outputs["expanded_f4"]["complete"] == true)
        });
    let ratio = match (outputs.get("cp_split"), outputs.get("direct_grid")) {
        (Some(cp), Some(direct)) => {
            let denominator = direct["charged_work"].as_u64().unwrap_or(0);
            if denominator == 0 {
                Value::Null
            } else {
                json!(cp["charged_work"].as_u64().unwrap_or(0) as f64 / denominator as f64)
            }
        }
        _ => Value::Null,
    };
    let enumeration_reduced = match (outputs.get("cp_split"), outputs.get("direct_grid")) {
        (Some(cp), Some(direct)) => {
            cp["work"]["grid_cells"].as_u64() < direct["work"]["grid_cells"].as_u64()
        }
        _ => false,
    };
    json!({
        "cell": name,
        "instance": {
            "p": instance.p,
            "a": instance.a,
            "b": instance.b,
            "base": instance.base,
            "target": instance.target,
        },
        "arms": outputs,
        "exact_outputs": exact_outputs,
        "independent_replay_errors": errors,
        "cp_over_direct_charged_work": ratio,
        "enumeration_reduced": enumeration_reduced,
    })
}

fn main() {
    let mut args = std::env::args().skip(1);
    let mut panel = "all".to_string();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--panel" => panel = args.next().expect("--panel requires dev, heldout, or all"),
            _ => panic!("unknown argument {arg}"),
        }
    }
    let mut cells = Vec::new();
    if panel == "dev" || panel == "all" {
        cells.extend(development_instances());
    }
    if panel == "heldout" || panel == "all" {
        cells.extend(held_out_instances(1));
        cells.extend(held_out_instances(2));
    }
    if cells.is_empty() {
        panic!("unknown panel {panel}");
    }
    let results: Vec<Value> = cells
        .into_iter()
        .map(|(name, instance)| run_cell(name, instance))
        .collect();
    let exact = results.iter().all(|cell| {
        cell["exact_outputs"] == true
            && cell["independent_replay_errors"]
                .as_array()
                .is_some_and(Vec::is_empty)
    });
    let ratios: Vec<f64> = results
        .iter()
        .filter_map(|cell| cell["cp_over_direct_charged_work"].as_f64())
        .collect();
    let every_ratio_below = !ratios.is_empty()
        && ratios.len() == results.len()
        && ratios.iter().all(|ratio| *ratio < 0.90);
    let enumeration_reduced = results
        .iter()
        .any(|cell| cell["enumeration_reduced"] == true);
    let escalate = exact && every_ratio_below && enumeration_reduced;
    let report = json!({
        "schema": "semaev.cp-evaluator.results/v1",
        "study_id": "SEMAEV-CP-EVALUATOR-20261222",
        "standing": "[pcc:unverified]",
        "panel": panel,
        "protocol": "research/semaev_cp_evaluator_20261222/PROTOCOL.md",
        "seed_manifest_sha256": "4f270dc8c2b0b25630930ea6211dceff8d7b1cce9144c0046ed7a0a5c8fa2fa4",
        "timing_scope": "operation counts only; no wall or RSS measurement",
        "cells": results,
        "summary": {
            "exact_outputs_and_replay": exact,
            "every_cp_direct_ratio_below_0_90": every_ratio_below,
            "enumeration_reduced_on_any_cell": enumeration_reduced,
            "escalate": escalate,
            "kill": !escalate,
        }
    });
    println!("{}", serde_json::to_string_pretty(&report).unwrap());
}
