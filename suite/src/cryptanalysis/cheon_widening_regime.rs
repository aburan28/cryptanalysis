//! Widening-regime study for the Cheon prescribed-lift family.
//!
//! Study `CHEON-WIDENING-REGIME-20261215`
//! (`research/prime_field_relation_next_20261211/cheon_widening_regime_20261215/`).
//! The merged cost line (selector + mod-prime screen) established the
//! family's verdict at the frozen sizes: alias-only, non-alias rank zero.
//! This study separates the two regime effects — larger subgroups (r = 17,
//! 43, 59, 71 on four new primes) and wider relation boxes
//! (`|a|,|b|<=B`, B in {8, 16, 32}) — with the composed instruments:
//!
//! - the bound-8 arm on the old primes (p=43, p=101) is a continuity
//!   control against the frozen selector+screen panel;
//! - the box arm (bound 8) on every prime is the paired losslessness
//!   reference;
//! - the widened arms answer the regime question: does a non-alias row
//!   appear anywhere?
//!
//! The screen searches the arm's relation box (its bound is parameterized
//! through `screen_cell`), so its losslessness is with respect to that
//! box.  Charged API operations only; the screen's small-field work stays
//! in its own counter class.  No timing claim.

use std::error::Error;
use std::fs;

use serde::Deserialize;
use serde_json::{json, Value};

use crate::cryptanalysis::cheon_lift::{evaluate_cell, evaluate_targets, CheonStudyInput};
use crate::cryptanalysis::cheon_selector::{
    compare_targets, evaluate_cell_selector, evaluate_targets_selector,
};
use crate::cryptanalysis::cheon_tail_screen::ScreenRuntime;
use crate::cryptanalysis::residual_walk::is_prime_u64;

#[derive(Deserialize)]
struct PrimeSpec {
    p: u64,
    #[serde(default)]
    role: String,
}

#[derive(Deserialize)]
struct RegimeInput {
    study_id: String,
    primes: Vec<PrimeSpec>,
    relation_bounds: Vec<i64>,
    base_size: usize,
    t_max: u64,
    t_representatives_per_point: usize,
    ordinate_shift: i64,
    screen_primes: Vec<u64>,
}

/// Rational-tail ops of a cell's `search` totals (same definition as the
/// tail-screen study: the expensive class the screen is measured against).
fn tail_ops(search: &Value) -> u64 {
    search["rational_add_calls"].as_u64().unwrap_or(0)
        + search["rational_scalar_mul_calls"].as_u64().unwrap_or(0)
        + search["rational_on_curve_checks"].as_u64().unwrap_or(0)
        + search["xedni_replay_calls"].as_u64().unwrap_or(0)
}

/// Execute the frozen widening-regime study and write its canonical
/// pretty JSON.
pub fn run_widening_regime_study(
    input_path: &str,
    output_path: &str,
) -> Result<(), Box<dyn Error>> {
    let input: RegimeInput = serde_json::from_slice(&fs::read(input_path)?)?;
    if input.base_size != 6
        || input.t_max != 64
        || input.t_representatives_per_point != 4
        || input.ordinate_shift != 8
    {
        return Err("frozen regime parameters changed".into());
    }
    if input.relation_bounds.is_empty()
        || input.relation_bounds[0] != 8
        || input.relation_bounds.windows(2).any(|w| w[0] >= w[1])
        || input.relation_bounds.last().copied().unwrap_or(0) > 64
    {
        return Err("bound arms must start at 8, strictly increase, and stay <= 64".into());
    }
    for &ell in &input.screen_primes {
        if ell < 3 || ell % 2 == 0 || !is_prime_u64(ell) {
            return Err("screen primes must be odd primes".into());
        }
    }

    let mut regime_rows = Vec::new();
    let mut target_rows = Vec::new();

    for spec in &input.primes {
        let p = spec.p;
        let base_input = CheonStudyInput {
            study_id: input.study_id.clone(),
            development_primes: vec![p],
            held_out_primes: vec![],
            base_size: input.base_size,
            t_max: input.t_max,
            t_representatives_per_point: input.t_representatives_per_point,
            ordinate_shift: input.ordinate_shift,
            relation_coefficient_bound: 8,
        };

        // Bound-8 reference arms: the original box pipeline and the
        // selector+screen arm must agree row-for-row.
        let box_cell = evaluate_cell(&base_input, "regime", p)?;
        let mut rt8 = ScreenRuntime::new(input.screen_primes.clone());
        let (sel8, _) = evaluate_cell_selector(&base_input, "regime", p, false, Some(&mut rt8))?;
        let relations_identical = box_cell["relations"] == sel8["relations"];

        let box_targets = evaluate_targets(&base_input, "regime", p)?;
        let mut rt8t = ScreenRuntime::new(input.screen_primes.clone());
        let sel_targets = evaluate_targets_selector(&base_input, "regime", p, Some(&mut rt8t))?;
        let targets_identical = compare_targets(&box_targets, &sel_targets);

        // Bound arms: the selector+screen arm at each bound.  Bound 8
        // reuses the arm above.
        let mut bound_rows = Vec::new();
        for &bound in &input.relation_bounds {
            if bound == 8 {
                bound_rows.push(json!({
                    "bound": 8,
                    "relations": sel8["relations"],
                    "summary": sel8["summary"],
                    "search": sel8["search"],
                    "selector": sel8["selector"],
                    "screen_stats": rt8.stats.to_json(),
                    "tail_rational_ops": tail_ops(&sel8["search"]),
                }));
                continue;
            }
            let arm_input = CheonStudyInput {
                relation_coefficient_bound: bound,
                ..base_input.clone()
            };
            let mut rt = ScreenRuntime::new(input.screen_primes.clone());
            let (cell, _) = evaluate_cell_selector(&arm_input, "regime", p, false, Some(&mut rt))?;
            bound_rows.push(json!({
                "bound": bound,
                "relations": cell["relations"],
                "summary": cell["summary"],
                "search": cell["search"],
                "selector": cell["selector"],
                "screen_stats": rt.stats.to_json(),
                "tail_rational_ops": tail_ops(&cell["search"]),
            }));
            if cell["summary"]["valid"].as_bool() != Some(true) {
                return Err(format!("a cell control failed at p={p} bound={bound}").into());
            }
        }

        regime_rows.push(json!({
            "p": p,
            "role": spec.role,
            "relations_identical_box_vs_selector_bound8": relations_identical,
            "targets_identical_box_vs_selector_bound8": targets_identical,
            "box_reference_bound8": {
                "relations": box_cell["relations"],
                "summary": box_cell["summary"],
            },
            "bounds": bound_rows,
        }));
        target_rows.push(json!({
            "p": p,
            "box": box_targets,
            "selector": sel_targets,
        }));

        // Hard controls: losslessness and target equality at bound 8.
        if !(relations_identical && targets_identical) {
            return Err(format!(
                "regime arms disagree at bound 8 on p={p} (relations={relations_identical}, targets={targets_identical})"
            )
            .into());
        }
    }

    // Verdicts.
    let p1_arms = regime_rows.iter().all(|row| {
        row["relations_identical_box_vs_selector_bound8"].as_bool() == Some(true)
            && row["targets_identical_box_vs_selector_bound8"].as_bool() == Some(true)
    });
    let p2_monotone = regime_rows.iter().all(|row| {
        let counts: Vec<u64> = row["bounds"]
            .as_array()
            .map(|arms| {
                arms.iter()
                    .map(|a| {
                        a["summary"]["certified_global_relations"]
                            .as_u64()
                            .unwrap_or(0)
                    })
                    .collect()
            })
            .unwrap_or_default();
        counts.windows(2).all(|w| w[0] <= w[1])
    });
    let p2_strict = regime_rows.iter().any(|row| {
        let counts: Vec<u64> = row["bounds"]
            .as_array()
            .map(|arms| {
                arms.iter()
                    .map(|a| {
                        a["summary"]["certified_global_relations"]
                            .as_u64()
                            .unwrap_or(0)
                    })
                    .collect()
            })
            .unwrap_or_default();
        counts.windows(2).any(|w| w[0] < w[1])
    });
    let p3_positive = regime_rows.iter().any(|row| {
        row["bounds"]
            .as_array()
            .map(|arms| {
                arms.iter().any(|a| {
                    a["bound"].as_i64().unwrap_or(0) >= 16
                        && a["summary"]["rank_beyond_degree_through_three"]
                            .as_u64()
                            .unwrap_or(0)
                            > 0
                })
            })
            .unwrap_or(false)
    });
    let p4_targets = target_rows.iter().all(|row| {
        row["box"]["all_returned_candidates_correct"].as_bool() == Some(true)
            && row["selector"]["all_returned_candidates_correct"].as_bool() == Some(true)
    });
    // P5: starvation at bound 8 across the new primes.
    let new_prime_relations: Vec<u64> = regime_rows
        .iter()
        .filter(|row| row["role"].as_str().unwrap_or("").starts_with("new"))
        .map(|row| {
            row["bounds"]
                .as_array()
                .and_then(|arms| arms.first())
                .and_then(|a| a["summary"]["certified_global_relations"].as_u64())
                .unwrap_or(0)
        })
        .collect();
    let p5_starvation = !new_prime_relations.is_empty()
        && new_prime_relations.iter().sum::<u64>() <= 4
        && new_prime_relations.contains(&0);

    let report = json!({
        "schema": "cheon-widening-regime.compact-evidence/v1",
        "study_id": input.study_id,
        "source_curve": "y^2=x(x^2-x+16)",
        "screen_primes": input.screen_primes,
        "bounds": input.relation_bounds,
        "summary": {
            "P1_arms_identical_holds": p1_arms,
            "P1_frozen_continuity": "delegated to the committed validation script against the frozen selector+screen results",
            "P2_monotonicity_holds": p2_monotone,
            "P2_strict_increase_somewhere": p2_strict,
            "P3_non_alias_positive_holds": p3_positive,
            "P4_targets_correct": p4_targets,
            "P5_starvation_holds": p5_starvation,
            "new_prime_bound8_relations": new_prime_relations,
            "primes": regime_rows.len(),
            "all_valid": regime_rows.iter().all(|row| {
                row["bounds"].as_array().map(|arms| {
                    arms.iter().all(|a| {
                        a["summary"]["valid"].as_bool() == Some(true)
                    })
                }).unwrap_or(false)
            }),
        },
        "regime": regime_rows,
        "target_controls": target_rows,
        "scope": "Deterministic widening-regime successor to the merged cost line; the screen changes cost, never relation output; not an asymptotic or deployed-target claim.",
        "standing": "[pcc:unverified]",
    });
    let mut bytes = serde_json::to_vec_pretty(&report)?;
    bytes.push(b'\n');
    fs::write(output_path, bytes)?;
    if !p1_arms || !p4_targets {
        return Err("an arm-disagreement or target-correctness control failed".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regime_driver_small_run_continuity() {
        // Small integration control: p=43 at bound 8 only.  The driver
        // must run, the arms must agree, and the bound-8 arm must
        // reproduce the frozen panel's 16 certified relations.
        let dir = std::env::temp_dir();
        let input_path = dir.join("cheon-regime-test-input.json");
        let output_path = dir.join("cheon-regime-test-output.json");
        let input = json!({
            "study_id": "CHEON-WIDENING-REGIME-TEST",
            "primes": [{"p": 43, "role": "old_continuity"}],
            "relation_bounds": [8],
            "base_size": 6,
            "t_max": 64,
            "t_representatives_per_point": 4,
            "ordinate_shift": 8,
            "screen_primes": [1009, 1013],
        });
        fs::write(&input_path, serde_json::to_vec_pretty(&input).unwrap()).unwrap();
        let result =
            run_widening_regime_study(input_path.to_str().unwrap(), output_path.to_str().unwrap());
        assert!(result.is_ok(), "regime small run failed: {result:?}");
        let out: Value = serde_json::from_slice(&fs::read(&output_path).unwrap()).unwrap();
        assert_eq!(out["summary"]["P1_arms_identical_holds"], json!(true));
        assert_eq!(out["summary"]["P4_targets_correct"], json!(true));
        assert_eq!(out["summary"]["all_valid"], json!(true));
        let row = &out["regime"][0];
        assert_eq!(row["p"], json!(43));
        let bound8 = &row["bounds"][0];
        assert_eq!(bound8["bound"], json!(8));
        assert_eq!(
            bound8["summary"]["certified_global_relations"],
            json!(16),
            "the bound-8 arm must reproduce the frozen panel's 16 relations"
        );
        let _ = fs::remove_file(&input_path);
        let _ = fs::remove_file(&output_path);
    }
}
