//! Dependency-screen prime-set study for the Cheon rational tail.
//!
//! Study `CHEON-SCREEN-SET-20261215`
//! (`research/prime_field_relation_next_20261211/cheon_screen_set_20261215/`).
//! The certification-screen study closed P4 with an exact mechanism: the
//! frozen dependency screen passes a cell at the first prime that finds a
//! relation-box witness (or when reduction is bad), so a rejection
//! requires *every* prime in the set to have good reduction and no
//! witness.  Two theorems of the frozen `screen_cell` logic follow:
//!
//! 1. **Subset monotonicity.**  For `S ⊆ T`, `rejections(S) ⊇
//!    rejections(T)` — a smaller set rejects at least as many cells.
//! 2. **Losslessness for any set.**  A cell with a rational relation
//!    `(a,b)` in the box passes every set: at each prime, either
//!    reduction is bad (pass unconditionally) or the relation reduces to
//!    a witness in the screen's box convention.
//!
//! Arms: A = the frozen pair `{1009,1013}` (continuity control), D =
//! `{1009}`, E = `{1013}` (the singleton choice is measured), F =
//! `{1009}` + the merged certification screen at `ell_c=1009` (the full
//! cost-polish stack).  The driver composes the existing frozen
//! instruments; no change to the screen or certification code.  Charged
//! API operations only; screen work stays in its own counter classes.
//! No timing claim.

use std::error::Error;
use std::fs;

use serde::Deserialize;
use serde_json::{json, Value};

use crate::cryptanalysis::cheon_cert_screen::{
    evaluate_cell_cert_screen, evaluate_targets_selector_cert, CertStats,
};
use crate::cryptanalysis::cheon_lift::CheonStudyInput;
use crate::cryptanalysis::cheon_selector::{
    compare_targets, evaluate_cell_selector, evaluate_targets_selector,
};
use crate::cryptanalysis::cheon_tail_screen::ScreenRuntime;

/// Rational-tail ops of a cell's `search` totals (same definition as the
/// frozen tail-screen and certification-screen studies).
fn tail_ops(search: &Value) -> u64 {
    search["rational_add_calls"].as_u64().unwrap_or(0)
        + search["rational_scalar_mul_calls"].as_u64().unwrap_or(0)
        + search["rational_on_curve_checks"].as_u64().unwrap_or(0)
        + search["xedni_replay_calls"].as_u64().unwrap_or(0)
}

/// Strip the provenance-only `certification_path` field from relation
/// rows (arm F's rows carry it; the frozen schema does not).
fn strip_paths(relations: &Value) -> Vec<Value> {
    relations
        .as_array()
        .cloned()
        .unwrap_or_default()
        .into_iter()
        .map(|row| {
            let mut row = row;
            if let Some(obj) = row.as_object_mut() {
                obj.remove("certification_path");
            }
            row
        })
        .collect()
}

/// Dependency-screen prime sets, one per arm.
#[derive(Deserialize)]
struct ScreenSets {
    #[serde(rename = "A")]
    a: Vec<u64>,
    #[serde(rename = "D")]
    d: Vec<u64>,
    #[serde(rename = "E")]
    e: Vec<u64>,
    #[serde(rename = "F")]
    f: Vec<u64>,
}

/// Input for the screen-set study.
#[derive(Deserialize)]
struct ScreenSetInput {
    #[serde(flatten)]
    study: CheonStudyInput,
    #[serde(rename = "dependency_screen_sets")]
    screen_sets: ScreenSets,
    #[serde(rename = "certification_screen_prime")]
    cert_prime: u64,
}

impl ScreenSets {
    fn all_primes(&self) -> impl Iterator<Item = &u64> {
        self.a
            .iter()
            .chain(self.d.iter())
            .chain(self.e.iter())
            .chain(self.f.iter())
    }
}

/// Execute the frozen screen-set study and write its canonical pretty
/// JSON.  Arms A/D/E/F run on every prime, paired on identical inputs;
/// the validation script compares arm A against the frozen tail-screen
/// reference.
pub fn run_screen_set_study(input_path: &str, output_path: &str) -> Result<(), Box<dyn Error>> {
    let input: ScreenSetInput = serde_json::from_slice(&fs::read(input_path)?)?;
    let study = &input.study;
    if study.base_size != 6
        || study.t_max != 64
        || study.t_representatives_per_point != 4
        || study.ordinate_shift != 8
        || study.relation_coefficient_bound != 8
    {
        return Err("frozen screen-set parameters changed".into());
    }
    for &ell in input.screen_sets.all_primes() {
        if ell < 3
            || ell.is_multiple_of(2)
            || !crate::cryptanalysis::residual_walk::is_prime_u64(ell)
        {
            return Err("dependency screen primes must be odd primes".into());
        }
    }
    if input.cert_prime < 3
        || input.cert_prime.is_multiple_of(2)
        || !crate::cryptanalysis::residual_walk::is_prime_u64(input.cert_prime)
    {
        return Err("certification prime must be an odd prime".into());
    }

    let mut per_prime_rows = Vec::new();
    let mut target_rows = Vec::new();

    for (phase, primes) in [
        ("development", &study.development_primes),
        ("held_out", &study.held_out_primes),
    ] {
        for &p in primes {
            // Arm A: the frozen pair screen (continuity control).
            let mut rt_a = ScreenRuntime::new(input.screen_sets.a.clone());
            let (cell_a, _) = evaluate_cell_selector(study, phase, p, false, Some(&mut rt_a))?;
            // Arm D: single prime 1009.
            let mut rt_d = ScreenRuntime::new(input.screen_sets.d.clone());
            let (cell_d, _) = evaluate_cell_selector(study, phase, p, false, Some(&mut rt_d))?;
            // Arm E: single prime 1013.
            let mut rt_e = ScreenRuntime::new(input.screen_sets.e.clone());
            let (cell_e, _) = evaluate_cell_selector(study, phase, p, false, Some(&mut rt_e))?;
            // Arm F: single prime + certification screen (full stack).
            let mut rt_f = ScreenRuntime::new(input.screen_sets.f.clone());
            let mut cert_stats = CertStats::default();
            let cell_f = evaluate_cell_cert_screen(
                study,
                phase,
                p,
                &mut rt_f,
                input.cert_prime,
                &mut cert_stats,
            )?;

            // Hard controls: identical ordered relation rows across arms
            // (provenance field stripped), identical summaries, all valid.
            let rows_a = strip_paths(&cell_a["relations"]);
            let relations_identical = rows_a == strip_paths(&cell_d["relations"])
                && rows_a == strip_paths(&cell_e["relations"])
                && rows_a == strip_paths(&cell_f["relations"]);
            let summary_identical = {
                let fields = [
                    "certified_global_relations",
                    "source_relation_rank",
                    "rank_beyond_line_conic",
                    "rank_beyond_degree_through_three",
                    "all_global_replays",
                    "all_source_replays",
                    "coefficient_mutations_rejected",
                    "valid",
                ];
                fields.iter().all(|f| {
                    cell_a["summary"][f] == cell_d["summary"][f]
                        && cell_a["summary"][f] == cell_e["summary"][f]
                        && cell_a["summary"][f] == cell_f["summary"][f]
                })
            };
            if !(relations_identical && summary_identical) {
                return Err(format!(
                    "screen-set arms disagree at p={p} (relations={relations_identical}, summary={summary_identical})"
                )
                .into());
            }
            for (name, cell) in [
                ("A", &cell_a),
                ("D", &cell_d),
                ("E", &cell_e),
                ("F", &cell_f),
            ] {
                if cell["summary"]["valid"].as_bool() != Some(true) {
                    return Err(format!("arm {name} has a failed control at p={p}").into());
                }
            }
            if phase == "development"
                && cert_stats.dev_rational_rechecks != cert_stats.dev_rational_agreements
            {
                return Err(
                    format!("dev-phase rational re-certification disagrees at p={p}").into(),
                );
            }

            // Targets on arms A and F (P5).
            let mut rt_a_t = ScreenRuntime::new(input.screen_sets.a.clone());
            let targets_a = evaluate_targets_selector(study, phase, p, Some(&mut rt_a_t))?;
            let mut rt_f_t = ScreenRuntime::new(input.screen_sets.f.clone());
            let mut cert_stats_t = CertStats::default();
            let targets_f = evaluate_targets_selector_cert(
                study,
                phase,
                p,
                &mut rt_f_t,
                input.cert_prime,
                &mut cert_stats_t,
            )?;
            let targets_identical = compare_targets(&targets_a, &targets_f);
            if !targets_identical {
                return Err(format!("target recovery sets differ between arms at p={p}").into());
            }
            if targets_a["all_returned_candidates_correct"].as_bool() != Some(true)
                || targets_f["all_returned_candidates_correct"].as_bool() != Some(true)
            {
                return Err(format!("an invalid target candidate at p={p}").into());
            }
            target_rows.push(json!({
                "phase": phase,
                "p": p,
                "arm_a": targets_a,
                "arm_f": targets_f,
                "identical": targets_identical,
            }));

            per_prime_rows.push(json!({
                "phase": phase,
                "p": p,
                "relations_identical_across_arms": relations_identical,
                "summary_identical_across_arms": summary_identical,
                // Full relation rows for independent validation: arm A
                // verbatim (frozen continuity), arms D/E/F stripped.
                "arm_a_relations": cell_a["relations"],
                "arm_d_relations_stripped": strip_paths(&cell_d["relations"]),
                "arm_e_relations_stripped": strip_paths(&cell_e["relations"]),
                "arm_f_relations_stripped": strip_paths(&cell_f["relations"]),
                "arm_a": {
                    "relations": cell_a["summary"]["certified_global_relations"],
                    "tail_rational_ops": tail_ops(&cell_a["search"]),
                    "screen_rejections": rt_a.stats.cells_rejected,
                    "screen_passed": rt_a.stats.cells_passed,
                },
                "arm_d": {
                    "relations": cell_d["summary"]["certified_global_relations"],
                    "tail_rational_ops": tail_ops(&cell_d["search"]),
                    "screen_rejections": rt_d.stats.cells_rejected,
                    "screen_passed": rt_d.stats.cells_passed,
                },
                "arm_e": {
                    "relations": cell_e["summary"]["certified_global_relations"],
                    "tail_rational_ops": tail_ops(&cell_e["search"]),
                    "screen_rejections": rt_e.stats.cells_rejected,
                    "screen_passed": rt_e.stats.cells_passed,
                },
                "arm_f": {
                    "relations": cell_f["summary"]["certified_global_relations"],
                    "tail_rational_ops": tail_ops(&cell_f["search"]),
                    "screen_rejections": rt_f.stats.cells_rejected,
                    "screen_passed": rt_f.stats.cells_passed,
                    "cert": cert_stats.to_json(),
                },
            }));
        }
    }

    // Verdicts.
    let p1_arms = per_prime_rows.iter().all(|row| {
        row["relations_identical_across_arms"].as_bool() == Some(true)
            && row["summary_identical_across_arms"].as_bool() == Some(true)
    });
    // P2 (theorem-backed): singleton rejection counts >= pair's everywhere.
    let p2_monotone = per_prime_rows.iter().all(|row| {
        let rej_a = row["arm_a"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_d = row["arm_d"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_e = row["arm_e"]["screen_rejections"].as_u64().unwrap_or(0);
        rej_d >= rej_a && rej_e >= rej_a
    });
    // P3: tail(D) <= tail(A) and tail(E) <= tail(A) on every prime,
    // strict wherever the rejection count strictly increases; tail(F) <
    // tail(D) wherever the certification screen fired, equal otherwise.
    let p3_tail = per_prime_rows.iter().all(|row| {
        let rej_a = row["arm_a"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_d = row["arm_d"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_e = row["arm_e"]["screen_rejections"].as_u64().unwrap_or(0);
        let tail_a = row["arm_a"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let tail_d = row["arm_d"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let tail_e = row["arm_e"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let tail_f = row["arm_f"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let fires = row["arm_f"]["cert"]["fires"].as_u64().unwrap_or(0);
        (tail_d <= tail_a && (rej_d == rej_a || tail_d < tail_a))
            && (tail_e <= tail_a && (rej_e == rej_a || tail_e < tail_a))
            && ((fires == 0 && tail_f == tail_d) || (fires > 0 && tail_f < tail_d))
    });
    // P4: the stack strictly cuts the frozen pair's tail on every active
    // prime (a dependency-screen rejection by either the pair or the
    // singleton, or a certification-screen firing) and is equal on primes
    // with neither.
    let p4_stack = per_prime_rows.iter().all(|row| {
        let rej_a = row["arm_a"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_d = row["arm_d"]["screen_rejections"].as_u64().unwrap_or(0);
        let fires = row["arm_f"]["cert"]["fires"].as_u64().unwrap_or(0);
        let tail_a = row["arm_a"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let tail_f = row["arm_f"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let active = rej_a > 0 || rej_d > 0 || fires > 0;
        if active {
            tail_f < tail_a
        } else {
            tail_f == tail_a
        }
    });
    let p5_targets = target_rows
        .iter()
        .all(|row| row["identical"].as_bool() == Some(true));
    let all_valid = per_prime_rows
        .iter()
        .all(|row| row["relations_identical_across_arms"].as_bool() == Some(true));

    let report = json!({
        "schema": "cheon-screen-set.compact-evidence/v1",
        "study_id": study.study_id,
        "source_curve": "y^2=x(x^2-x+16)",
        "dependency_screen_sets": {
            "A": input.screen_sets.a,
            "D": input.screen_sets.d,
            "E": input.screen_sets.e,
            "F": input.screen_sets.f,
        },
        "cert_prime": input.cert_prime,
        "summary": {
            "P1_arms_identical_holds": p1_arms,
            "P1_frozen_continuity": "delegated to the committed validation script against the frozen tail-screen reference",
            "P2_subset_monotonicity_holds": p2_monotone,
            "P3_tail_reduction_holds": p3_tail,
            "P4_stack_holds": p4_stack,
            "P5_targets_identical_holds": p5_targets,
            "all_valid": all_valid,
            "primes": per_prime_rows.len(),
        },
        "per_prime": per_prime_rows,
        "target_controls": target_rows,
        "scope": "Deterministic screen-set successor to the certification screen; the screen set changes dependency-rejection cost, never relation output; not an asymptotic or deployed-target claim.",
        "standing": "[pcc:unverified]",
    });
    let mut bytes = serde_json::to_vec_pretty(&report)?;
    bytes.push(b'\n');
    fs::write(output_path, bytes)?;
    if !p1_arms || !p5_targets || !all_valid {
        return Err("an arm-disagreement, target or control failure".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn screen_set_small_run_continuity() {
        // Small integration control: p=43 only.  All four arms must run,
        // agree row-for-row, reproduce the frozen panel's 16 certified
        // relations at p=43, and satisfy the theorem-backed monotonicity.
        let dir = std::env::temp_dir();
        let input_path = dir.join("cheon-screen-set-test-input.json");
        let output_path = dir.join("cheon-screen-set-test-output.json");
        let input = json!({
            "study_id": "CHEON-SCREEN-SET-TEST",
            "development_primes": [43],
            "held_out_primes": [],
            "base_size": 6,
            "t_max": 64,
            "t_representatives_per_point": 4,
            "ordinate_shift": 8,
            "relation_coefficient_bound": 8,
            "dependency_screen_sets": {
                "A": [1009, 1013],
                "D": [1009],
                "E": [1013],
                "F": [1009],
            },
            "certification_screen_prime": 1009,
        });
        fs::write(&input_path, serde_json::to_vec_pretty(&input).unwrap()).unwrap();
        let result =
            run_screen_set_study(input_path.to_str().unwrap(), output_path.to_str().unwrap());
        assert!(result.is_ok(), "screen-set small run failed: {result:?}");
        let out: Value = serde_json::from_slice(&fs::read(&output_path).unwrap()).unwrap();
        assert_eq!(out["summary"]["P1_arms_identical_holds"], json!(true));
        assert_eq!(out["summary"]["P2_subset_monotonicity_holds"], json!(true));
        assert_eq!(out["summary"]["P5_targets_identical_holds"], json!(true));
        assert_eq!(out["summary"]["all_valid"], json!(true));
        let row = &out["per_prime"][0];
        assert_eq!(row["p"], json!(43));
        assert_eq!(
            row["arm_a"]["relations"],
            json!(16),
            "the control must reproduce the frozen panel's 16 relations at p=43"
        );
        assert_eq!(row["arm_d"]["relations"], json!(16));
        assert_eq!(row["arm_e"]["relations"], json!(16));
        assert_eq!(row["arm_f"]["relations"], json!(16));
        let _ = fs::remove_file(&input_path);
        let _ = fs::remove_file(&output_path);
    }
}
