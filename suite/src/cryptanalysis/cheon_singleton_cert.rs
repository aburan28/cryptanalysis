//! Singleton-certification study for the Cheon rational tail.
//!
//! Study `CHEON-SINGLETON-CERT-20261216`
//! (`research/prime_field_relation_next_20261211/cheon_singleton_cert_20261216/`).
//! The screen-set study measured that the singleton `{1013}` dominates
//! `{1009}` on the frozen corpus (rejections >=, tail strictly lower at
//! p=101/103/107).  This study freezes that dominance as a bet in the
//! full stack and measures the dedicated certification prime the
//! certification-screen study never tested.
//!
//! Arms: A = the frozen pair `{1009,1013}` (continuity control); F =
//! `{1009}` + certification screen at `ell_c=1009` (cross-study control:
//! must reproduce the screen-set study's frozen arm-F numbers); G =
//! `{1013}` + certification screen at `ell_c=1009` (isolates the
//! dependency singleton); H = `{1013}` + certification screen at
//! `ell_c=1013` (dedicated cert prime; measured without a bet).
//!
//! The driver composes the existing frozen instruments; no change to the
//! screen or certification code.  Charged API operations only; screen
//! work stays in its own counter classes.  No timing claim.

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
/// frozen tail-screen, certification-screen and screen-set studies).
fn tail_ops(search: &Value) -> u64 {
    search["rational_add_calls"].as_u64().unwrap_or(0)
        + search["rational_scalar_mul_calls"].as_u64().unwrap_or(0)
        + search["rational_on_curve_checks"].as_u64().unwrap_or(0)
        + search["xedni_replay_calls"].as_u64().unwrap_or(0)
}

/// Strip the provenance-only `certification_path` field from relation
/// rows (the cert-screen arms' rows carry it; the frozen schema does
/// not).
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
    #[serde(rename = "F")]
    f: Vec<u64>,
    #[serde(rename = "G")]
    g: Vec<u64>,
    #[serde(rename = "H")]
    h: Vec<u64>,
}

/// Certification-screen primes, one per cert-screen arm.
#[derive(Deserialize)]
struct CertPrimes {
    #[serde(rename = "F")]
    f: u64,
    #[serde(rename = "G")]
    g: u64,
    #[serde(rename = "H")]
    h: u64,
}

/// Input for the singleton-cert study.
#[derive(Deserialize)]
struct SingletonCertInput {
    #[serde(flatten)]
    study: CheonStudyInput,
    #[serde(rename = "dependency_screen_sets")]
    screen_sets: ScreenSets,
    #[serde(rename = "certification_screen_primes")]
    cert_primes: CertPrimes,
}

impl ScreenSets {
    fn all_primes(&self) -> impl Iterator<Item = &u64> {
        self.a
            .iter()
            .chain(self.f.iter())
            .chain(self.g.iter())
            .chain(self.h.iter())
    }
}

impl CertPrimes {
    fn all_primes(&self) -> impl Iterator<Item = u64> {
        [self.f, self.g, self.h].into_iter()
    }
}

/// The primes where the screen-set study measured `tail(E) < tail(D)`
/// (the dominance bet of P3 is strict there) and where it measured
/// equality (the bet is equality there).  Frozen in PREDICTIONS.json.
const P3B_STRICT: [u64; 3] = [101, 103, 107];
const P3B_EQUAL: [u64; 5] = [31, 43, 59, 83, 109];

/// Execute the frozen singleton-cert study and write its canonical
/// pretty JSON.  Arms A/F/G/H run on every prime, paired on identical
/// inputs; the validation script compares arm A against the frozen
/// tail-screen and lifting references and arm F against the frozen
/// screen-set arm-F numbers.
pub fn run_singleton_cert_study(input_path: &str, output_path: &str) -> Result<(), Box<dyn Error>> {
    let input: SingletonCertInput = serde_json::from_slice(&fs::read(input_path)?)?;
    let study = &input.study;
    if study.base_size != 6
        || study.t_max != 64
        || study.t_representatives_per_point != 4
        || study.ordinate_shift != 8
        || study.relation_coefficient_bound != 8
    {
        return Err("frozen singleton-cert parameters changed".into());
    }
    for &ell in input.screen_sets.all_primes() {
        if ell < 3
            || ell.is_multiple_of(2)
            || !crate::cryptanalysis::residual_walk::is_prime_u64(ell)
        {
            return Err("dependency screen primes must be odd primes".into());
        }
    }
    for ell in input.cert_primes.all_primes() {
        if ell < 3
            || ell.is_multiple_of(2)
            || !crate::cryptanalysis::residual_walk::is_prime_u64(ell)
        {
            return Err("certification primes must be odd primes".into());
        }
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
            // Arm F: {1009} + cert screen (cross-study control).
            let mut rt_f = ScreenRuntime::new(input.screen_sets.f.clone());
            let mut cert_stats_f = CertStats::default();
            let cell_f = evaluate_cell_cert_screen(
                study,
                phase,
                p,
                &mut rt_f,
                input.cert_primes.f,
                &mut cert_stats_f,
            )?;
            // Arm G: {1013} + cert screen at the same cert prime as F.
            let mut rt_g = ScreenRuntime::new(input.screen_sets.g.clone());
            let mut cert_stats_g = CertStats::default();
            let cell_g = evaluate_cell_cert_screen(
                study,
                phase,
                p,
                &mut rt_g,
                input.cert_primes.g,
                &mut cert_stats_g,
            )?;
            // Arm H: {1013} + dedicated cert screen.
            let mut rt_h = ScreenRuntime::new(input.screen_sets.h.clone());
            let mut cert_stats_h = CertStats::default();
            let cell_h = evaluate_cell_cert_screen(
                study,
                phase,
                p,
                &mut rt_h,
                input.cert_primes.h,
                &mut cert_stats_h,
            )?;

            // Hard controls: identical ordered relation rows across arms
            // (provenance field stripped), identical summaries, all valid.
            let rows_a = strip_paths(&cell_a["relations"]);
            let relations_identical = rows_a == strip_paths(&cell_f["relations"])
                && rows_a == strip_paths(&cell_g["relations"])
                && rows_a == strip_paths(&cell_h["relations"]);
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
                    cell_a["summary"][f] == cell_f["summary"][f]
                        && cell_a["summary"][f] == cell_g["summary"][f]
                        && cell_a["summary"][f] == cell_h["summary"][f]
                })
            };
            if !(relations_identical && summary_identical) {
                return Err(format!(
                    "singleton-cert arms disagree at p={p} (relations={relations_identical}, summary={summary_identical})"
                )
                .into());
            }
            for (name, cell) in [
                ("A", &cell_a),
                ("F", &cell_f),
                ("G", &cell_g),
                ("H", &cell_h),
            ] {
                if cell["summary"]["valid"].as_bool() != Some(true) {
                    return Err(format!("arm {name} has a failed control at p={p}").into());
                }
            }
            if phase == "development" {
                for (name, stats) in [
                    ("F", &cert_stats_f),
                    ("G", &cert_stats_g),
                    ("H", &cert_stats_h),
                ] {
                    if stats.dev_rational_rechecks != stats.dev_rational_agreements {
                        return Err(format!(
                            "dev-phase rational re-certification disagrees for arm {name} at p={p}"
                        )
                        .into());
                    }
                }
            }

            // Targets on arms A and G (P5).
            let mut rt_a_t = ScreenRuntime::new(input.screen_sets.a.clone());
            let targets_a = evaluate_targets_selector(study, phase, p, Some(&mut rt_a_t))?;
            let mut rt_g_t = ScreenRuntime::new(input.screen_sets.g.clone());
            let mut cert_stats_t = CertStats::default();
            let targets_g = evaluate_targets_selector_cert(
                study,
                phase,
                p,
                &mut rt_g_t,
                input.cert_primes.g,
                &mut cert_stats_t,
            )?;
            let targets_identical = compare_targets(&targets_a, &targets_g);
            if !targets_identical {
                return Err(format!("target recovery sets differ between arms at p={p}").into());
            }
            if targets_a["all_returned_candidates_correct"].as_bool() != Some(true)
                || targets_g["all_returned_candidates_correct"].as_bool() != Some(true)
            {
                return Err(format!("an invalid target candidate at p={p}").into());
            }
            target_rows.push(json!({
                "phase": phase,
                "p": p,
                "arm_a": targets_a,
                "arm_g": targets_g,
                "identical": targets_identical,
            }));

            per_prime_rows.push(json!({
                "phase": phase,
                "p": p,
                "relations_identical_across_arms": relations_identical,
                "summary_identical_across_arms": summary_identical,
                // Full relation rows for independent validation: arm A
                // verbatim (frozen continuity), arms F/G/H stripped.
                "arm_a_relations": cell_a["relations"],
                "arm_f_relations_stripped": strip_paths(&cell_f["relations"]),
                "arm_g_relations_stripped": strip_paths(&cell_g["relations"]),
                "arm_h_relations_stripped": strip_paths(&cell_h["relations"]),
                "arm_a": {
                    "relations": cell_a["summary"]["certified_global_relations"],
                    "tail_rational_ops": tail_ops(&cell_a["search"]),
                    "screen_rejections": rt_a.stats.cells_rejected,
                    "screen_passed": rt_a.stats.cells_passed,
                },
                "arm_f": {
                    "relations": cell_f["summary"]["certified_global_relations"],
                    "tail_rational_ops": tail_ops(&cell_f["search"]),
                    "screen_rejections": rt_f.stats.cells_rejected,
                    "screen_passed": rt_f.stats.cells_passed,
                    "cert": cert_stats_f.to_json(),
                },
                "arm_g": {
                    "relations": cell_g["summary"]["certified_global_relations"],
                    "tail_rational_ops": tail_ops(&cell_g["search"]),
                    "screen_rejections": rt_g.stats.cells_rejected,
                    "screen_passed": rt_g.stats.cells_passed,
                    "cert": cert_stats_g.to_json(),
                },
                "arm_h": {
                    "relations": cell_h["summary"]["certified_global_relations"],
                    "tail_rational_ops": tail_ops(&cell_h["search"]),
                    "screen_rejections": rt_h.stats.cells_rejected,
                    "screen_passed": rt_h.stats.cells_passed,
                    "cert": cert_stats_h.to_json(),
                },
            }));
        }
    }

    // Verdicts.
    let p1_arms = per_prime_rows.iter().all(|row| {
        row["relations_identical_across_arms"].as_bool() == Some(true)
            && row["summary_identical_across_arms"].as_bool() == Some(true)
    });
    // P2 (theorem-backed): every stack arm rejects at least as many cells
    // as the frozen pair.  The exact cross-study equalities against the
    // frozen screen-set arm-D/arm-E counts are delegated to the
    // validation script.
    let p2_monotone = per_prime_rows.iter().all(|row| {
        let rej_a = row["arm_a"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_f = row["arm_f"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_g = row["arm_g"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_h = row["arm_h"]["screen_rejections"].as_u64().unwrap_or(0);
        rej_f >= rej_a && rej_g >= rej_a && rej_h >= rej_a
    });
    // P3a (theorem-backed shape): tail(G) <= tail(A) and tail(H) <=
    // tail(A) on every prime, strict wherever the rejection count
    // strictly increases.
    let p3a_tail = per_prime_rows.iter().all(|row| {
        let rej_a = row["arm_a"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_g = row["arm_g"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_h = row["arm_h"]["screen_rejections"].as_u64().unwrap_or(0);
        let tail_a = row["arm_a"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let tail_g = row["arm_g"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let tail_h = row["arm_h"]["tail_rational_ops"].as_u64().unwrap_or(0);
        (tail_g <= tail_a && (rej_g == rej_a || tail_g < tail_a))
            && (tail_h <= tail_a && (rej_h == rej_a || tail_h < tail_a))
    });
    // P3b (measured dominance bet): tail(G) == tail(F) at the primes
    // where the screen-set study measured tail(E) == tail(D), and
    // tail(G) < tail(F) where it measured tail(E) < tail(D).
    let p3b_dominance = per_prime_rows.iter().all(|row| {
        let p = row["p"].as_u64().unwrap_or(0);
        let tail_f = row["arm_f"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let tail_g = row["arm_g"]["tail_rational_ops"].as_u64().unwrap_or(0);
        if P3B_STRICT.contains(&p) {
            tail_g < tail_f
        } else if P3B_EQUAL.contains(&p) {
            tail_g == tail_f
        } else {
            false
        }
    });
    // P4: the stack G strictly cuts the frozen pair's tail on every
    // active prime (a dependency-screen rejection by the pair or G, or a
    // certification-screen firing on G) and is equal on primes with
    // neither.
    let p4_stack = per_prime_rows.iter().all(|row| {
        let rej_a = row["arm_a"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_g = row["arm_g"]["screen_rejections"].as_u64().unwrap_or(0);
        let fires = row["arm_g"]["cert"]["fires"].as_u64().unwrap_or(0);
        let tail_a = row["arm_a"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let tail_g = row["arm_g"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let active = rej_a > 0 || rej_g > 0 || fires > 0;
        if active {
            tail_g < tail_a
        } else {
            tail_g == tail_a
        }
    });
    let p5_targets = target_rows
        .iter()
        .all(|row| row["identical"].as_bool() == Some(true));
    let all_valid = per_prime_rows
        .iter()
        .all(|row| row["relations_identical_across_arms"].as_bool() == Some(true));

    let report = json!({
        "schema": "cheon-singleton-cert.compact-evidence/v1",
        "study_id": study.study_id,
        "source_curve": "y^2=x(x^2-x+16)",
        "dependency_screen_sets": {
            "A": input.screen_sets.a,
            "F": input.screen_sets.f,
            "G": input.screen_sets.g,
            "H": input.screen_sets.h,
        },
        "certification_screen_primes": {
            "F": input.cert_primes.f,
            "G": input.cert_primes.g,
            "H": input.cert_primes.h,
        },
        "summary": {
            "P1_arms_identical_holds": p1_arms,
            "P1_frozen_continuity": "delegated to the committed validation script against the frozen tail-screen, lifting and screen-set references",
            "P2_subset_monotonicity_holds": p2_monotone,
            "P3_tail_reduction_holds": p3a_tail && p3b_dominance,
            "P3a_tail_shape_holds": p3a_tail,
            "P3b_dominance_bet_holds": p3b_dominance,
            "P4_stack_holds": p4_stack,
            "P5_targets_identical_holds": p5_targets,
            "all_valid": all_valid,
            "primes": per_prime_rows.len(),
        },
        "per_prime": per_prime_rows,
        "target_controls": target_rows,
        "scope": "Deterministic singleton-certification successor to the screen-set study; the screen set and the certification prime change dependency-rejection and certification cost, never relation output; not an asymptotic or deployed-target claim.",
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
    fn singleton_cert_small_run_continuity() {
        // Small integration control: p=43 only.  All four arms must run,
        // agree row-for-row, reproduce the frozen panel's 16 certified
        // relations at p=43, and satisfy the theorem-backed monotonicity.
        let dir = std::env::temp_dir();
        let input_path = dir.join("cheon-singleton-cert-test-input.json");
        let output_path = dir.join("cheon-singleton-cert-test-output.json");
        let input = json!({
            "study_id": "CHEON-SINGLETON-CERT-TEST",
            "development_primes": [43],
            "held_out_primes": [],
            "base_size": 6,
            "t_max": 64,
            "t_representatives_per_point": 4,
            "ordinate_shift": 8,
            "relation_coefficient_bound": 8,
            "dependency_screen_sets": {
                "A": [1009, 1013],
                "F": [1009],
                "G": [1013],
                "H": [1013],
            },
            "certification_screen_primes": {
                "F": 1009,
                "G": 1009,
                "H": 1013,
            },
        });
        fs::write(&input_path, serde_json::to_vec_pretty(&input).unwrap()).unwrap();
        let result =
            run_singleton_cert_study(input_path.to_str().unwrap(), output_path.to_str().unwrap());
        assert!(
            result.is_ok(),
            "singleton-cert small run failed: {result:?}"
        );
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
        assert_eq!(row["arm_f"]["relations"], json!(16));
        assert_eq!(row["arm_g"]["relations"], json!(16));
        assert_eq!(row["arm_h"]["relations"], json!(16));
        let _ = fs::remove_file(&input_path);
        let _ = fs::remove_file(&output_path);
    }
}
