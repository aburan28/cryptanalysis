//! Bound-16 certification-prime interaction study for the Cheon tail.
//!
//! Study `CHEON-BOUND16-CERT-20261216`
//! (`research/prime_field_relation_next_20261211/cheon_bound16_cert_20261216/`).
//! The singleton-cert study closed with an exact mechanism at p=43: the
//! two singleton screens reject the same count of cells but different
//! sets, and the certification screen amplifies the difference
//! (inconclusive survivors pay rational certification, +400 = 4 x 100
//! rational ops).  The frozen `screen_cell` scans the bound-wide
//! relation-box, so at bound 16 the rejection structure itself changes:
//! a cell rejected at the wider bound is also rejected at the narrower
//! bound (theorem), and the relation-count box containment is
//! monotone.  Arms: A = the frozen pair `{1009,1013}` (control); F =
//! `{1009}` + certification screen at `ell_c=1009`; G = `{1013}` +
//! certification screen at `ell_c=1009`; H = `{1013}` + certification
//! screen at `ell_c=1013` (the adopted stack of the singleton-cert
//! study).
//!
//! The interaction (tail(G) versus tail(F), inconclusive counts) is a
//! measurement without a frozen bet; the bound-8 comparison is
//! delegated to the committed validation script against the frozen
//! singleton-cert evidence.  The driver composes the existing frozen
//! instruments; no change to the screen or certification code.
//! Charged API operations only; screen work stays in its own counter
//! classes.  No timing claim.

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
/// frozen tail-screen, certification-screen, screen-set and
/// singleton-cert studies).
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

/// Input for the bound-16 study.
#[derive(Deserialize)]
struct Bound16CertInput {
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

/// Execute the frozen bound-16 study and write its canonical pretty
/// JSON.  Arms A/F/G/H run on every prime, paired on identical inputs;
/// the validation script compares the relation and rejection counts
/// against the frozen bound-8 singleton-cert evidence (box-containment
/// monotonicity).
pub fn run_bound16_cert_study(input_path: &str, output_path: &str) -> Result<(), Box<dyn Error>> {
    let input: Bound16CertInput = serde_json::from_slice(&fs::read(input_path)?)?;
    let study = &input.study;
    if study.base_size != 6
        || study.t_max != 64
        || study.t_representatives_per_point != 4
        || study.ordinate_shift != 8
        || study.relation_coefficient_bound != 16
    {
        return Err("frozen bound-16 parameters changed".into());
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
            // Arm A: the frozen pair screen (control).
            let mut rt_a = ScreenRuntime::new(input.screen_sets.a.clone());
            let (cell_a, _) = evaluate_cell_selector(study, phase, p, false, Some(&mut rt_a))?;
            // Arm F: {1009} + cert screen.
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
            // Arm H: {1013} + dedicated cert screen (adopted stack).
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
                    "bound-16 arms disagree at p={p} (relations={relations_identical}, summary={summary_identical})"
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

            // Targets on arms A and H (P5).
            let mut rt_a_t = ScreenRuntime::new(input.screen_sets.a.clone());
            let targets_a = evaluate_targets_selector(study, phase, p, Some(&mut rt_a_t))?;
            let mut rt_h_t = ScreenRuntime::new(input.screen_sets.h.clone());
            let mut cert_stats_t = CertStats::default();
            let targets_h = evaluate_targets_selector_cert(
                study,
                phase,
                p,
                &mut rt_h_t,
                input.cert_primes.h,
                &mut cert_stats_t,
            )?;
            let targets_identical = compare_targets(&targets_a, &targets_h);
            if !targets_identical {
                return Err(format!("target recovery sets differ between arms at p={p}").into());
            }
            if targets_a["all_returned_candidates_correct"].as_bool() != Some(true)
                || targets_h["all_returned_candidates_correct"].as_bool() != Some(true)
            {
                return Err(format!("an invalid target candidate at p={p}").into());
            }
            target_rows.push(json!({
                "phase": phase,
                "p": p,
                "arm_a": targets_a,
                "arm_h": targets_h,
                "identical": targets_identical,
            }));

            per_prime_rows.push(json!({
                "phase": phase,
                "p": p,
                "relations_identical_across_arms": relations_identical,
                "summary_identical_across_arms": summary_identical,
                // Full relation rows for independent validation: arm A
                // verbatim, arms F/G/H stripped.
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
    // as the frozen pair.  The bound monotonicity against the frozen
    // bound-8 evidence is delegated to the validation script.
    let p2_monotone = per_prime_rows.iter().all(|row| {
        let rej_a = row["arm_a"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_f = row["arm_f"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_g = row["arm_g"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_h = row["arm_h"]["screen_rejections"].as_u64().unwrap_or(0);
        rej_f >= rej_a && rej_g >= rej_a && rej_h >= rej_a
    });
    // P3 (theorem-backed shape): tail(F/G/H) <= tail(A) on every prime,
    // strict wherever the rejection count strictly increases.
    let p3_tail = per_prime_rows.iter().all(|row| {
        let rej_a = row["arm_a"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_f = row["arm_f"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_g = row["arm_g"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_h = row["arm_h"]["screen_rejections"].as_u64().unwrap_or(0);
        let tail_a = row["arm_a"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let tail_f = row["arm_f"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let tail_g = row["arm_g"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let tail_h = row["arm_h"]["tail_rational_ops"].as_u64().unwrap_or(0);
        (tail_f <= tail_a && (rej_f == rej_a || tail_f < tail_a))
            && (tail_g <= tail_a && (rej_g == rej_a || tail_g < tail_a))
            && (tail_h <= tail_a && (rej_h == rej_a || tail_h < tail_a))
    });
    // P4: the adopted stack H strictly cuts the frozen pair's tail on
    // every active prime (a dependency-screen rejection by the pair or
    // H, or a certification-screen firing on H) and is equal on primes
    // with neither.
    let p4_stack = per_prime_rows.iter().all(|row| {
        let rej_a = row["arm_a"]["screen_rejections"].as_u64().unwrap_or(0);
        let rej_h = row["arm_h"]["screen_rejections"].as_u64().unwrap_or(0);
        let fires = row["arm_h"]["cert"]["fires"].as_u64().unwrap_or(0);
        let tail_a = row["arm_a"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let tail_h = row["arm_h"]["tail_rational_ops"].as_u64().unwrap_or(0);
        let active = rej_a > 0 || rej_h > 0 || fires > 0;
        if active {
            tail_h < tail_a
        } else {
            tail_h == tail_a
        }
    });
    let p5_targets = target_rows
        .iter()
        .all(|row| row["identical"].as_bool() == Some(true));
    let all_valid = per_prime_rows
        .iter()
        .all(|row| row["relations_identical_across_arms"].as_bool() == Some(true));

    let report = json!({
        "schema": "cheon-bound16-cert.compact-evidence/v1",
        "study_id": study.study_id,
        "source_curve": "y^2=x(x^2-x+16)",
        "relation_coefficient_bound": study.relation_coefficient_bound,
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
            "P1_bound_monotonicity": "delegated to the committed validation script against the frozen bound-8 singleton-cert evidence",
            "P2_subset_monotonicity_holds": p2_monotone,
            "P3_tail_reduction_holds": p3_tail,
            "P4_stack_holds": p4_stack,
            "P5_targets_identical_holds": p5_targets,
            "all_valid": all_valid,
            "primes": per_prime_rows.len(),
        },
        "per_prime": per_prime_rows,
        "target_controls": target_rows,
        "scope": "Deterministic bound-16 successor to the singleton-cert study; the bound widens the dependency screen's witness box and the relation search, the screen set and the certification prime change certification cost, never relation output; not an asymptotic or deployed-target claim.",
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
    fn bound16_small_run_continuity() {
        // Small integration control: p=43 only, bound 16.  All four arms
        // must run, agree row-for-row, satisfy the theorem-backed
        // monotonicity, and find at least the frozen bound-8 panel's 16
        // certified relations at p=43 (box containment).
        let dir = std::env::temp_dir();
        let input_path = dir.join("cheon-bound16-cert-test-input.json");
        let output_path = dir.join("cheon-bound16-cert-test-output.json");
        let input = json!({
            "study_id": "CHEON-BOUND16-CERT-TEST",
            "development_primes": [43],
            "held_out_primes": [],
            "base_size": 6,
            "t_max": 64,
            "t_representatives_per_point": 4,
            "ordinate_shift": 8,
            "relation_coefficient_bound": 16,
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
            run_bound16_cert_study(input_path.to_str().unwrap(), output_path.to_str().unwrap());
        // Static message: the error value can carry file-content snippets
        // (serde parse errors), which CodeQL flags as cleartext logging of
        // sensitive information; the driver's own errors are descriptive
        // when the replay binary propagates them.
        assert!(result.is_ok(), "bound-16 small run failed");
        let out: Value = serde_json::from_slice(&fs::read(&output_path).unwrap()).unwrap();
        assert_eq!(out["summary"]["P1_arms_identical_holds"], json!(true));
        assert_eq!(out["summary"]["P2_subset_monotonicity_holds"], json!(true));
        assert_eq!(out["summary"]["P5_targets_identical_holds"], json!(true));
        assert_eq!(out["summary"]["all_valid"], json!(true));
        let row = &out["per_prime"][0];
        assert_eq!(row["p"], json!(43));
        let count = row["arm_a"]["relations"].as_u64().unwrap_or(0);
        assert!(
            count >= 16,
            "bound-16 must find at least the frozen bound-8 panel's 16 relations at p=43 (box containment), found {count}"
        );
        for arm in ["arm_f", "arm_g", "arm_h"] {
            assert_eq!(row[arm]["relations"], json!(count));
        }
        let _ = fs::remove_file(&input_path);
        let _ = fs::remove_file(&output_path);
    }
}
