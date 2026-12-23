use cryptanalysis_suite::cryptanalysis::semaev_cp_evaluator::tropical::{
    evaluate_cell_screen, evaluate_shift, shift_selections, TropicalArm, TropicalOutput,
};
use cryptanalysis_suite::cryptanalysis::semaev_cp_evaluator::{
    development_instances, evaluate, held_out_instances, independent_group_replay, EvalOutput,
    EvaluatorArm, PublicInstance,
};
use cryptanalysis_suite::ecc::{field::FieldElement, point::Point as EccPoint};
use num_bigint::BigUint;
use num_traits::ToPrimitive;
use serde_json::{json, Value};
use std::collections::BTreeMap;

fn direct_json(output: &EvalOutput) -> Value {
    json!({
        "complete": output.complete,
        "errors": output.errors,
        "work": output.work,
        "charged_work": output.work.charged_work(),
        "logical_retained_bytes": output.work.logical_retained_bytes(),
        "relations": output.relation_records(),
    })
}

fn tropical_json(output: &TropicalOutput) -> Value {
    json!({
        "complete": output.complete,
        "errors": output.errors,
        "work": output.work,
        "stats": output.stats,
        "selections": output.selections,
        "r5_charged_work": output.work.charged_work(),
        "tropical_integer_ops": output.stats.tropical_integer_ops(),
        "complete_work": output.complete_work(),
        "logical_retained_bytes": output.logical_retained_bytes(),
        "relations": output.relation_records(),
    })
}

fn run_cell(name: String, instance: PublicInstance) -> Value {
    let direct = evaluate(&instance, EvaluatorArm::DirectGrid);
    let mut errors = Vec::new();
    let mut arms = BTreeMap::new();
    let mut exact = BTreeMap::new();
    let direct_map = direct.as_ref().ok().map(|output| output.relations.clone());
    match &direct {
        Ok(output) => {
            if let Err(error) = independent_group_replay(&instance, &output.relations) {
                errors.push(format!("direct replay: {error}"));
            }
            arms.insert("direct_grid", direct_json(output));
        }
        Err(error) => errors.push(format!("direct: {error}")),
    }
    match evaluate_cell_screen(&instance) {
        Ok(output) => {
            if let Err(error) = independent_group_replay(&instance, &output.relations) {
                errors.push(format!("cell screen replay: {error}"));
            }
            exact.insert(
                "tropical_cell_screen",
                direct_map.as_ref() == Some(&output.relations),
            );
            arms.insert("tropical_cell_screen", tropical_json(&output));
        }
        Err(error) => errors.push(format!("cell screen: {error}")),
    }
    if instance.base.len() == 3 {
        for arm in TropicalArm::ALL {
            match evaluate_shift(&instance, arm) {
                Ok(output) => {
                    if let Err(error) = independent_group_replay(&instance, &output.relations) {
                        errors.push(format!("{} replay: {error}", arm.name()));
                    }
                    exact.insert(
                        arm.name(),
                        output.complete && direct_map.as_ref() == Some(&output.relations),
                    );
                    arms.insert(arm.name(), tropical_json(&output));
                }
                Err(error) => errors.push(format!("{}: {error}", arm.name())),
            }
        }
    }
    let tropical_null_selections_equal =
        match (arms.get("tropical_shift_f4"), arms.get("null_valuation_f4")) {
            (Some(tropical), Some(null)) => tropical["selections"]
                .as_array()
                .zip(null["selections"].as_array())
                .is_some_and(|(tropical, null)| {
                    tropical.len() == null.len()
                        && tropical
                            .iter()
                            .zip(null)
                            .all(|(tropical, null)| tropical["selected"] == null["selected"])
                }),
            _ => false,
        };
    let matrix_gate = match (arms.get("full_shift_f4"), arms.get("tropical_shift_f4")) {
        (Some(full), Some(tropical)) => {
            let full_elements = full["stats"]["max_f4_matrix_elements"]
                .as_u64()
                .unwrap_or(0);
            let tropical_elements = tropical["stats"]["max_f4_matrix_elements"]
                .as_u64()
                .unwrap_or(0);
            let compared = full_elements > 0 || tropical_elements > 0;
            let pass = compared
                && full_elements > 0
                && tropical_elements * 10 <= full_elements * 9
                && tropical["complete_work"].as_u64().unwrap_or(u64::MAX)
                    < full["complete_work"].as_u64().unwrap_or(0);
            json!({"compared": compared, "pass": pass, "full_elements": full_elements, "tropical_elements": tropical_elements})
        }
        _ => json!({"compared": false, "pass": false}),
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
        "arms": arms,
        "exact": exact,
        "tropical_null_selections_equal": tropical_null_selections_equal,
        "matrix_gate": matrix_gate,
        "independent_replay_errors": errors,
    })
}

fn planted_instance(instance: &PublicInstance) -> Option<(PublicInstance, [u64; 4])> {
    let direct = evaluate(instance, EvaluatorArm::DirectGrid).ok()?;
    let (&key, &witness) = direct.relations.iter().next()?;
    let modulus = BigUint::from(instance.p);
    let curve_a = FieldElement::new(BigUint::from(instance.a), modulus.clone());
    let point = |x, y| EccPoint::Affine {
        x: FieldElement::new(BigUint::from(x), modulus.clone()),
        y: FieldElement::new(BigUint::from(y), modulus.clone()),
    };
    let left = point(key[0], witness[0]).add_vartime(&point(key[1], witness[1]), &curve_a);
    let right = point(key[2], witness[2]).add_vartime(&point(key[3], witness[3]), &curve_a);
    let EccPoint::Affine { x, y } = left.add_vartime(&right, &curve_a) else {
        return None;
    };
    Some((
        PublicInstance {
            target: (x.value.to_u64()?, y.value.to_u64()?),
            ..instance.clone()
        },
        key,
    ))
}

fn run_controls() -> Value {
    let instance = PublicInstance {
        p: 103,
        a: 0,
        b: 5,
        base: vec![2, 3, 19],
        target: (102, 2),
    };
    let Some((planted, planted_key)) = planted_instance(&instance) else {
        return json!({"pass": false, "error": "no planted relation"});
    };
    let direct = evaluate(&planted, EvaluatorArm::DirectGrid)
        .map(|output| output.relations.contains_key(&planted_key))
        .unwrap_or(false);
    let mut arms = BTreeMap::new();
    let mut planted_pass = direct;
    for arm in TropicalArm::ALL {
        let pass = evaluate_shift(&planted, arm)
            .map(|output| {
                (output.complete && output.relations.contains_key(&planted_key))
                    && independent_group_replay(&planted, &output.relations).is_ok()
            })
            .unwrap_or(false);
        planted_pass &= pass;
        arms.insert(arm.name(), pass);
    }
    let off_curve = PublicInstance {
        target: (instance.target.0, (instance.target.1 + 1) % instance.p),
        ..instance.clone()
    };
    let off_curve_rejected = TropicalArm::ALL
        .into_iter()
        .all(|arm| evaluate_shift(&off_curve, arm).is_err());
    let wrong_curve = PublicInstance {
        a: (instance.a + 1) % instance.p,
        ..instance.clone()
    };
    let wrong_curve_rejected = TropicalArm::ALL
        .into_iter()
        .all(|arm| evaluate_shift(&wrong_curve, arm).is_err());
    let wrong_field = PublicInstance {
        p: 104,
        ..instance.clone()
    };
    let wrong_field_rejected = TropicalArm::ALL
        .into_iter()
        .all(|arm| evaluate_shift(&wrong_field, arm).is_err());
    let natural_selections = shift_selections(&instance, TropicalArm::TropicalShift);
    let mutated_selections = shift_selections(&planted, TropicalArm::TropicalShift);
    let target_selection_changed = match (&natural_selections, &mutated_selections) {
        (Ok(natural), Ok(mutated)) => natural != mutated,
        _ => false,
    };
    json!({
        "planted_key": planted_key,
        "planted_direct": direct,
        "planted_arms": arms,
        "planted_pass": planted_pass,
        "off_curve_rejected": off_curve_rejected,
        "wrong_curve_rejected": wrong_curve_rejected,
        "wrong_field_rejected": wrong_field_rejected,
        "target_selection_changed": target_selection_changed,
        "natural_selections": natural_selections.ok(),
        "mutated_selections": mutated_selections.ok(),
        "pass": planted_pass && off_curve_rejected && wrong_curve_rejected && wrong_field_rejected,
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
    let controls = run_controls();
    let replay_clean = results.iter().all(|cell| {
        cell["independent_replay_errors"]
            .as_array()
            .is_some_and(Vec::is_empty)
    });
    let screen_exact = results
        .iter()
        .all(|cell| cell["exact"]["tropical_cell_screen"] == true);
    let f4_cells: Vec<_> = results
        .iter()
        .filter(|cell| cell["arms"].get("full_shift_f4").is_some())
        .collect();
    let shift_exact = !f4_cells.is_empty()
        && f4_cells.iter().all(|cell| {
            TropicalArm::ALL
                .into_iter()
                .all(|arm| cell["exact"][arm.name()] == true)
        });
    let matrix_cells = f4_cells
        .iter()
        .filter(|cell| cell["matrix_gate"]["compared"] == true)
        .count();
    let matrix_gate = matrix_cells > 0
        && f4_cells.iter().all(|cell| {
            cell["matrix_gate"]["compared"] != true || cell["matrix_gate"]["pass"] == true
        });
    let nonconvex = f4_cells.iter().any(|cell| {
        cell["arms"]["tropical_shift_f4"]["stats"]["nonconvex_cells"]
            .as_u64()
            .unwrap_or(0)
            > 0
    });
    let tropical_null_selection_mismatch_cells = f4_cells
        .iter()
        .filter(|cell| cell["tropical_null_selections_equal"] != true)
        .count();
    let complete_work_totals: BTreeMap<&str, u64> = TropicalArm::ALL
        .into_iter()
        .map(|arm| {
            (
                arm.name(),
                f4_cells
                    .iter()
                    .map(|cell| {
                        cell["arms"][arm.name()]["complete_work"]
                            .as_u64()
                            .unwrap_or(0)
                    })
                    .sum(),
            )
        })
        .collect();
    let escalate = replay_clean
        && screen_exact
        && shift_exact
        && matrix_gate
        && nonconvex
        && controls["pass"] == true;
    let report = json!({
        "schema": "semaev.tropical-shift.results/v1",
        "study_id": "TROPICAL-SEMAEV-20261223",
        "standing": "[pcc:unverified]",
        "panel": panel,
        "protocol": "research/tropical_semaev_20261223/PROTOCOL.md",
        "seed_manifest_sha256": "b1c60ed1bf43cf26800a09b9f58e128b6b2d2d9bd8939d34ff8e04c46ba33527",
        "timing_scope": "operation counts only; no wall or RSS measurement",
        "cells": results,
        "controls": controls,
        "summary": {
            "independent_replay_clean": replay_clean,
            "cell_screen_exact": screen_exact,
            "shift_arms_exact": shift_exact,
            "realized_matrix_cells": matrix_cells,
            "matrix_and_work_gate": matrix_gate,
            "nonconvex_observed": nonconvex,
            "tropical_null_selection_mismatch_cells": tropical_null_selection_mismatch_cells,
            "complete_work_totals": complete_work_totals,
            "escalate": escalate,
        }
    });
    println!("{}", serde_json::to_string_pretty(&report).unwrap());
}
