//! V2 re-derivation for PR #2795 (shifted-m2 quadratic-quotient Horner) from
//! `cells/*.jsonl` and `e2e.jsonl`.
//!
//! The PR #2755 reference figures are quoted by #2795 from PR #2755's own
//! report; this validator re-derives #2795's side of every ratio and treats the
//! #2755 side as an external datum it does not re-measure (recorded as such).

use crate::json::{read_jsonl, J};
use crate::report::Check;
use crate::stats::mean;

/// PR #2755's reported per-target all-8 charged ops, as pinned in #2795's driver.
fn pr2755(p: u64, d: u64) -> Option<f64> {
    match (p, d) {
        (131, 3) => Some(51_952.0),
        (149, 3) => Some(52_446.0),
        (137, 4) => Some(590_984.0),
        (157, 5) => Some(3_431_931.0),
        (1009, 5) | (4099, 5) => Some(3_431_931.0),
        _ => None,
    }
}

/// Group order r of each frozen instance (SEEDS.json "instances").
fn order(p: u64) -> Option<f64> {
    match p {
        131 => Some(139.0),
        149 => Some(151.0),
        137 => Some(157.0),
        157 => Some(151.0),
        1009 => Some(997.0),
        4099 => Some(4129.0),
        _ => None,
    }
}

/// One component cell and the expectations frozen for it in PROTOCOL.md
/// section 3, quoted there from #2795's REPORT.md "Component results" table.
struct CellSpec {
    stem: &'static str,
    p: u64,
    d: u64,
    targets: usize,
    relations: usize,
    ops_per_target: f64,
    ratio_vs_pr2755: Option<f64>,
}

const fn cell(stem: &'static str, p: u64, d: u64, targets: usize, relations: usize, ops_per_target: f64, ratio_vs_pr2755: Option<f64>) -> CellSpec {
    CellSpec { stem, p, d, targets, relations, ops_per_target, ratio_vs_pr2755 }
}

const CELLS: &[CellSpec] = &[
    cell("fresh-p131-d3", 131, 3, 138, 160, 2406.2, Some(21.59)),
    cell("fresh-p149-d3", 149, 3, 150, 158, 2360.5, Some(22.22)),
    cell("fresh-p137-d4", 137, 4, 156, 444, 6207.9, Some(95.20)),
    cell("fresh-p157-d5", 157, 5, 32, 198, 13329.3, Some(257.47)),
    cell("probe-p1009-d5", 1009, 5, 32, 31, 12388.7, Some(277.0)),
    cell("probe-p4099-d5", 4099, 5, 32, 5, 12249.7, Some(280.2)),
    cell("probe-p4099-d6", 4099, 6, 16, 9, 22428.2, None),
    cell("replicate-p131-d3-rep1", 131, 3, 138, 158, 2368.3, Some(21.9)),
    cell("replicate-p131-d3-rep2", 131, 3, 138, 158, 2374.3, Some(21.9)),
];

/// MITM query ops per target, frozen from REPORT.md "P4 — honest ceiling".
fn mitm_expect(p: u64, d: u64) -> Option<f64> {
    match (p, d) {
        (131, 3) => Some(119.6),
        (137, 4) => Some(159.5),
        (157, 5) => Some(199.4),
        (1009, 5) => Some(199.8),
        (4099, 5) => Some(200.0),
        (4099, 6) => Some(240.0),
        _ => None,
    }
}

fn components(dir: &str, out: &mut Vec<Check>) -> Result<(), String> {
    let mut total_targets = 0usize;
    let mut total_mismatch = 0usize;
    for CellSpec { stem, p, d, targets: e_targets, relations: e_rel, ops_per_target: e_ops, ratio_vs_pr2755: e_ratio } in CELLS {
        let rows = read_jsonl(&format!("{dir}/cells/{stem}.jsonl"))?;
        let targets = rows.len();
        total_targets += targets;

        // relations: sum of the ground-truth relation count over targets
        let relations: f64 = rows.iter().filter_map(|r| r.f("truth_relations")).sum();

        // P1: the method must equal exhaustive ground truth on every target
        let eq = rows.iter().filter(|r| r.b("shifted_equals_truth") == Some(true)).count();
        total_mismatch += targets - eq;

        // charged ops per target
        let ops: Vec<f64> = rows.iter().filter_map(|r| r.get("shifted_ops").and_then(|o| o.f("total"))).collect();
        let Some(ops_per_target) = mean(&ops) else {
            out.push(Check::unfalsifiable(
                &format!("2795.cell.{stem}.ops"),
                "mean charged ops per target",
                "no shifted_ops.total on any row",
            ));
            continue;
        };

        out.push(Check::counts(&format!("2795.cell.{stem}.targets"), "targets in cell", targets, targets, *e_targets, *e_targets));
        out.push(Check::approx(&format!("2795.cell.{stem}.relations"), "ground-truth relations found", relations, *e_rel as f64, 0.5));
        out.push(Check::counts(&format!("2795.cell.{stem}.agree"), "targets where shifted-m2 equals exhaustive ground truth", eq, targets, *e_targets, *e_targets));
        out.push(Check::approx(&format!("2795.cell.{stem}.ops_per_target"), "mean charged ops per target", ops_per_target, *e_ops, 0.05));

        if let (Some(ratio_exp), Some(base)) = (e_ratio, pr2755(*p, *d)) {
            let ratio = base / ops_per_target;
            // the report prints 21.59x / 22.22x / 95.20x / 257.47x to 2 dp, and
            // 277.0x / 280.2x / 21.9x to 1 dp
            let tol: f64 = if *ratio_exp >= 100.0 || (*ratio_exp - ratio_exp.round()).abs() < 1e-9 { 0.05 } else { 0.005 };
            out.push(Check::approx(
                &format!("2795.cell.{stem}.ratio_vs_pr2755"),
                "PR #2755 reported ops/target divided by re-derived shifted-m2 ops/target",
                ratio,
                *ratio_exp,
                tol.max(0.05),
            ));
        }

        // MITM arm on the same base
        let mitm: Vec<f64> = rows.iter().filter_map(|r| r.get("mitm_query_ops").and_then(|o| o.f("total"))).collect();
        let mitm_eq = rows.iter().filter(|r| r.b("mitm_equals_truth") == Some(true)).count();
        if let (Some(mq), Some(me)) = (mean(&mitm), mitm_expect(*p, *d)) {
            out.push(Check::approx(&format!("2795.cell.{stem}.mitm_query_ops"), "mean MITM query ops per target", mq, me, 0.05));
            out.push(Check::counts(&format!("2795.cell.{stem}.mitm_agree"), "targets where MITM equals ground truth", mitm_eq, targets, *e_targets, *e_targets));
            // the report's honest ceiling: MITM is cheaper at every d >= 3
            out.push(Check::counts(
                &format!("2795.cell.{stem}.mitm_cheaper"),
                "MITM query is cheaper than shifted-m2 on this cell (1 = yes)",
                usize::from(mq < ops_per_target),
                1,
                1,
                1,
            ));
        }
    }
    out.push(Check::counts("2795.P1.total_mismatches", "mismatches against exhaustive ground truth over all component targets", total_mismatch, 0, 0, 0));
    out.push(Check::counts("2795.P1.total_targets", "component targets scored (incl. replicates)", total_targets, total_targets, 832, 832));
    Ok(())
}

/// End-to-end arms: mean trials, S = trials/sqrt(r), mean ops and ops/rho.
/// (cell stem, p, expected m2 trials, hybrid trials, rho trials, hybrid ops/rho)
const E2E: &[(&str, u64, f64, f64, f64, f64)] = &[
    ("e2e-p131-d3", 131, 31.25, 7.00, 14.50, 4.96),
    ("e2e-p1009-d5", 1009, 95.69, 15.69, 28.00, 37.4),
    ("e2e-p4099-d5", 4099, 343.56, 55.88, 69.44, 101.5),
];

fn end_to_end(dir: &str, out: &mut Vec<Check>) -> Result<(), String> {
    let rows = read_jsonl(&format!("{dir}/e2e.jsonl"))?;
    for (stem, p, e_m2, e_hy, e_rho, e_ops_over_rho) in E2E {
        let rs: Vec<&J> = rows.iter().filter(|r| r.s("cell") == Some(*stem)).collect();
        if rs.is_empty() {
            out.push(Check::unfalsifiable(&format!("2795.e2e.{stem}"), "end-to-end cell", "no rows with this cell tag"));
            continue;
        }
        let arm_trials = |arm: &str, field: &str| -> Vec<f64> {
            rs.iter().filter_map(|r| r.get(arm).and_then(|a| a.f(field))).collect()
        };
        let m2 = arm_trials("m2_only", "trials");
        let hy = arm_trials("hybrid", "trials");
        let rh = arm_trials("rho", "steps");
        let verified = |arm: &str| rs.iter().filter(|r| r.get(arm).and_then(|a| a.b("verified")) == Some(true)).count();

        out.push(Check::counts(&format!("2795.e2e.{stem}.recovery_hybrid"), "hybrid targets with [k]G = Q verified", verified("hybrid"), rs.len(), 16, 16));
        out.push(Check::counts(&format!("2795.e2e.{stem}.recovery_m2"), "m2-only targets verified", verified("m2_only"), rs.len(), 16, 16));
        out.push(Check::counts(&format!("2795.e2e.{stem}.recovery_rho"), "matched rho targets verified", verified("rho"), rs.len(), 16, 16));

        for (arm, v, e) in [("m2_only", &m2, e_m2), ("hybrid", &hy, e_hy), ("rho", &rh, e_rho)] {
            if let Some(m) = mean(v) {
                out.push(Check::approx(&format!("2795.e2e.{stem}.{arm}.mean_trials"), "mean trials (rho: steps)", m, *e, 0.005));
                if let Some(r) = order(*p) {
                    out.push(Check::note(
                        &format!("2795.e2e.{stem}.{arm}.S"),
                        &format!("S = mean trials / sqrt(r) = {:.3} (r = {r})", m / r.sqrt()),
                    ));
                }
            }
        }

        // field-op totals and the ratio to the matched rho arm
        let ops = |arm: &str| -> Option<f64> {
            mean(&rs.iter().filter_map(|r| r.get(arm).and_then(|a| a.get("ops")).and_then(|o| o.f("total"))).collect::<Vec<f64>>())
        };
        if let (Some(h), Some(r)) = (ops("hybrid"), ops("rho")) {
            out.push(Check::approx(&format!("2795.e2e.{stem}.hybrid_ops_over_rho"), "mean hybrid field ops / mean rho field ops", h / r, *e_ops_over_rho, 0.05));
        }
    }

    // P3 trial drift against PR #2755's reported hybrid trials
    for (stem, pr2755_trials, expect_pct) in [("e2e-p1009-d5", 11.31, 38.7), ("e2e-p4099-d5", 43.19, 29.4)] {
        let hy: Vec<f64> = rows
            .iter()
            .filter(|r| r.s("cell") == Some(stem))
            .filter_map(|r| r.get("hybrid").and_then(|a| a.f("trials")))
            .collect();
        if let Some(m) = mean(&hy) {
            let pct = (m - pr2755_trials) / pr2755_trials * 100.0;
            out.push(Check::approx(
                &format!("2795.P3.trial_drift.{stem}"),
                "percent drift of mean hybrid trials vs PR #2755's reported mean",
                pct,
                expect_pct,
                0.05,
            ));
            out.push(Check::counts(
                &format!("2795.P3.drift_falsifier_fired.{stem}"),
                "pre-registered +/-25% trial-drift band is exceeded (1 = falsifier fired)",
                usize::from(pct.abs() > 25.0),
                1,
                1,
                1,
            ));
        }
    }
    Ok(())
}

pub fn run(dir: &str) -> Result<Vec<Check>, String> {
    let mut out = vec![];
    out.push(Check::note(
        "2795.external_datum",
        "PR #2755's per-target ops (51952 / 52446 / 590984 / 3431931) and hybrid trials (11.31 / 43.19) are quoted from PR #2755 and are NOT re-measured here; only #2795's side of each ratio is re-derived",
    ));
    components(dir, &mut out)?;
    end_to_end(dir, &mut out)?;
    Ok(out)
}
