//! V2 re-derivation for PR #2794 (QRS-Tower & QRS-Split) from `data/*.jsonl`.
//!
//! Each quantity is recomputed from the raw rows. Nothing here calls the
//! `qrs-tower` crate or reads its `results-summary.json`.

use crate::json::{read_jsonl, J};
use crate::report::Check;
use crate::stats::{geomean, mean};
use std::collections::BTreeMap;

const QRS_ARMS: [&str; 5] = ["expE", "sharedF", "quad", "split1", "split2"];

fn finished(r: &J) -> bool {
    matches!(r.s("status"), Some("sat") | Some("unsat"))
}

/// P1: every bijection row agrees with exhaustive ground truth, plus the
/// sign-flip and branch-shuffle controls and the repeat-stability count.
fn p1(rows: &[J], out: &mut Vec<Check>) {
    let total = rows.len();
    let agree = rows.iter().filter(|r| r.b("agree") == Some(true)).count();
    // independent of the `agree` flag: status must equal the recorded ground truth
    let status_eq_truth = rows
        .iter()
        .filter(|r| match (r.s("status"), r.s("truth")) {
            (Some(a), Some(b)) => a == b,
            _ => false,
        })
        .count();
    out.push(Check::counts("2794.P1.agree", "bijection rows agreeing with exhaustive ground truth", agree, total, 200, 200));
    out.push(Check::counts(
        "2794.P1.status_eq_truth",
        "bijection rows whose solver status equals the recorded truth (recomputed, not the agree flag)",
        status_eq_truth,
        total,
        200,
        200,
    ));

    let sf: Vec<&J> = rows.iter().filter(|r| r.get("signflip_agree").is_some()).collect();
    let sf_ok = sf.iter().filter(|r| r.b("signflip_agree") == Some(true)).count();
    out.push(Check::counts("2794.P1.signflip", "sign-flip control (-R same status as R)", sf_ok, sf.len(), 60, 60));

    let sh: Vec<&J> = rows.iter().filter(|r| r.get("shuffle_agree").is_some()).collect();
    let sh_ok = sh.iter().filter(|r| r.b("shuffle_agree") == Some(true)).count();
    out.push(Check::counts("2794.P1.branch_shuffle", "Split branch-order permutation null", sh_ok, sh.len(), 12, 12));
}

/// Repeat-stability rows across the timing files.
fn repeat_stable(all: &[J], out: &mut Vec<Check>) {
    let have: Vec<&J> = all.iter().filter(|r| r.get("repeat_stable").is_some()).collect();
    let ok = have.iter().filter(|r| r.b("repeat_stable") == Some(true)).count();
    out.push(Check::counts("2794.P1.repeat_stable", "timing rows reported structurally identical across repeats", ok, have.len(), 417, 417));
}

/// P2: best QRS arm has D <= PKM D and columns <= PKM columns on every counted
/// cell. A cell is (phase, inst, m, t); that grouping is what reproduces the
/// report's 26 / 6 / 32 split.
fn p2(rows: &[J], out: &mut Vec<Check>) {
    let mut cells: BTreeMap<(String, String, i64, i64), Vec<&J>> = BTreeMap::new();
    for r in rows {
        let k = (
            r.s("phase").unwrap_or("?").to_string(),
            r.s("inst").unwrap_or("?").to_string(),
            r.i("m").unwrap_or(-1),
            r.i("t").unwrap_or(-1),
        );
        cells.entry(k).or_default().push(r);
    }
    let (mut both, mut pkm_timeout, mut dev, mut holdout, mut violations) = (0, 0, 0, 0, 0);
    let mut violation_detail = vec![];
    for ((phase, inst, m, t), rs) in &cells {
        let pkm: Vec<&&J> = rs.iter().filter(|r| r.s("arm") == Some("pkm")).collect();
        let qrs: Vec<&&J> = rs.iter().filter(|r| QRS_ARMS.contains(&r.s("arm").unwrap_or(""))).collect();
        let pkm_fin: Vec<&&J> = pkm.iter().copied().filter(|r| finished(r)).collect();
        let qrs_fin: Vec<&&J> = qrs.iter().copied().filter(|r| finished(r)).collect();
        let counted = if !pkm_fin.is_empty() && !qrs_fin.is_empty() {
            both += 1;
            let bd = qrs_fin.iter().filter_map(|r| r.f("D")).fold(f64::INFINITY, f64::min);
            let bc = qrs_fin.iter().filter_map(|r| r.f("max_cols")).fold(f64::INFINITY, f64::min);
            let pd = pkm_fin.iter().filter_map(|r| r.f("D")).fold(f64::INFINITY, f64::min);
            let pc = pkm_fin.iter().filter_map(|r| r.f("max_cols")).fold(f64::INFINITY, f64::min);
            if !(bd <= pd && bc <= pc) {
                violations += 1;
                violation_detail.push(format!("{phase}/{inst} m={m} t={t}: QRS D={bd} cols={bc} vs PKM D={pd} cols={pc}"));
            }
            true
        } else if !pkm.is_empty() && pkm_fin.is_empty() && !qrs_fin.is_empty() {
            pkm_timeout += 1;
            true
        } else {
            false
        };
        if counted {
            if phase == "dev" {
                dev += 1;
            } else {
                holdout += 1;
            }
        }
    }
    out.push(Check::counts("2794.P2.both_finished", "cells where PKM and a QRS arm both finished", both, both, 26, 26));
    out.push(Check::counts("2794.P2.pkm_timeout", "cells where PKM timed out and a QRS arm finished", pkm_timeout, pkm_timeout, 6, 6));
    out.push(Check::counts("2794.P2.counted_total", "counted cells in total", both + pkm_timeout, both + pkm_timeout, 32, 32));
    out.push(Check::counts("2794.P2.dev", "counted cells labelled development", dev, dev, 27, 27));
    out.push(Check::counts("2794.P2.holdout", "counted cells labelled hold-out", holdout, holdout, 5, 5));
    out.push(Check::counts("2794.P2.violations", "cells violating (QRS D <= PKM D and QRS cols <= PKM cols)", violations, violations, 0, 0));
    for d in violation_detail {
        out.push(Check::note("2794.P2.violation_detail", &d));
    }
}

/// P3: geometric mean of consecutive-level NNZ ratios, per (arm, m).
fn p3(rows: &[J], out: &mut Vec<Check>) {
    // NNZ per (arm, m, instance, t); the report presents m=4 as a range across
    // instances, so the growth law is computed per instance and then ranged.
    let mut by: BTreeMap<(String, i64, String), BTreeMap<i64, Vec<f64>>> = BTreeMap::new();
    for r in rows.iter().filter(|r| finished(r)) {
        if let (Some(arm), Some(m), Some(inst), Some(t), Some(nnz)) =
            (r.s("arm"), r.i("m"), r.s("inst"), r.i("t"), r.f("nnz_round_sum"))
        {
            if nnz > 0.0 {
                by.entry((arm.to_string(), m, inst.to_string())).or_default().entry(t).or_default().push(nnz);
            }
        }
    }
    // collapse to one growth rate per (arm, m, instance)
    let mut rate: BTreeMap<(String, i64), Vec<(String, f64, usize)>> = BTreeMap::new();
    for ((arm, m, inst), levels) in &by {
        let mut ts: Vec<(&i64, f64)> = levels.iter().filter_map(|(t, v)| mean(v).map(|x| (t, x))).collect();
        ts.sort_by_key(|(t, _)| **t);
        if ts.len() < 2 {
            continue;
        }
        let ratios: Vec<f64> = ts.windows(2).map(|w| w[1].1 / w[0].1).collect();
        if let Some(g) = geomean(&ratios) {
            rate.entry((arm.clone(), *m)).or_default().push((inst.clone(), g, ts.len()));
        }
    }
    // the same growth law with instances pooled at each level, which is what a
    // single quoted rate (`m=2`, `m=3`) in the report corresponds to
    let mut pooled: BTreeMap<(String, i64), BTreeMap<i64, Vec<f64>>> = BTreeMap::new();
    for ((arm, m, _), levels) in &by {
        let e = pooled.entry((arm.clone(), *m)).or_default();
        for (t, v) in levels {
            e.entry(*t).or_default().extend(v.iter().copied());
        }
    }
    let pooled_rate = |k: &(String, i64)| -> Option<f64> {
        let levels = pooled.get(k)?;
        let mut ts: Vec<(&i64, f64)> = levels.iter().filter_map(|(t, v)| mean(v).map(|x| (t, x))).collect();
        ts.sort_by_key(|(t, _)| **t);
        if ts.len() < 2 {
            return None;
        }
        geomean(&ts.windows(2).map(|w| w[1].1 / w[0].1).collect::<Vec<f64>>())
    };

    // frozen expectations from REPORT.md section 3 (P3)
    let expect: &[(&str, i64, f64, f64)] = &[
        ("expE", 2, 5.95, 6.05),
        ("split1", 2, 5.15, 5.25),
        ("pkm", 2, 5.05, 5.15),
        ("expE", 3, 35.5, 36.5),
        ("split1", 3, 34.5, 35.5),
        ("pkm", 3, 27.5, 28.5),
        ("expE", 4, 330.0, 430.0),
        ("split1", 4, 233.0, 250.0),
    ];

    for (k, rs) in &rate {
        let (arm, m) = k;
        let lo_got = rs.iter().map(|(_, g, _)| *g).fold(f64::INFINITY, f64::min);
        let hi_got = rs.iter().map(|(_, g, _)| *g).fold(f64::NEG_INFINITY, f64::max);
        let detail: Vec<String> = rs.iter().map(|(i, g, n)| format!("{i}={g:.1}x over {n} levels")).collect();
        let id = format!("2794.P3.nnz_growth.{arm}.m{m}");
        match expect.iter().find(|(a, mm, _, _)| a == arm && mm == m) {
            // `m=4` is quoted as a range across instances; everything else as one rate
            Some((_, _, lo, hi)) if (hi - lo).abs() >= 1.0 => {
                let ok = lo_got >= *lo && hi_got <= *hi;
                out.push(Check {
                    id,
                    what: format!("per-instance geometric-mean NNZ ratio range ({})", detail.join(", ")),
                    derived: format!("[{lo_got:.1}, {hi_got:.1}]"),
                    expected: format!("[{lo}, {hi}]"),
                    verdict: if ok { crate::report::Verdict::Pass } else { crate::report::Verdict::Fail },
                });
            }
            Some((_, _, lo, hi)) => match pooled_rate(k) {
                Some(g) => out.push(Check::range(
                    &id,
                    &format!("pooled geometric-mean NNZ ratio per added level ({})", detail.join(", ")),
                    g,
                    *lo,
                    *hi,
                )),
                None => out.push(Check::unfalsifiable(&id, "pooled NNZ growth", "fewer than two levels after pooling")),
            },
            None => out.push(Check::note(&id, &format!("[{lo_got:.1}, {hi_got:.1}]x per level ({}) — no frozen expectation in REPORT.md", detail.join(", ")))),
        }
    }
}

/// P4: BIL vs PKM_BAL on the matched cells.
fn p4(rows: &[J], out: &mut Vec<Check>) {
    // A cell is (inst, m, t), the same grouping P2 uses. Keying on target_kind
    // as well would split each cell in two and double the comparison count.
    let mut cells: BTreeMap<(String, i64, i64), Vec<&J>> = BTreeMap::new();
    for r in rows {
        let k = (r.s("inst").unwrap_or("?").to_string(), r.i("m").unwrap_or(-1), r.i("t").unwrap_or(-1));
        cells.entry(k).or_default().push(r);
    }
    let (mut compared, mut slower, mut more_cols) = (0, 0, 0);
    for rs in cells.values() {
        let t_of = |r: &&&J| r.f("cpu_median_s").or_else(|| r.f("cpu_s"));
        let best = |arm: &str, f: &dyn Fn(&&&J) -> Option<f64>| -> Option<f64> {
            rs.iter().filter(|r| r.s("arm") == Some(arm)).filter_map(|r| f(&r)).reduce(f64::min)
        };
        let cols = |r: &&&J| r.f("max_cols");
        if let (Some(bt), Some(pt)) = (best("bil", &t_of), best("pkm", &t_of)) {
            compared += 1;
            if bt > pt {
                slower += 1;
            }
            if let (Some(bc), Some(pc)) = (best("bil", &cols), best("pkm", &cols)) {
                if bc > pc {
                    more_cols += 1;
                }
            }
        }
    }
    out.push(Check::counts("2794.P4.bil_slower", "cells where the bilinear arm is slower than PKM_BAL", slower, compared, 6, 6));
    out.push(Check::counts("2794.P4.bil_more_cols", "cells where the bilinear arm uses more columns", more_cols, compared, 5, 6));
}

/// Matched rho arm: mean group operations per instance.
fn rho(rows: &[J], out: &mut Vec<Check>) {
    let mut by: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    for r in rows {
        if let (Some(i), Some(g)) = (r.s("inst"), r.f("group_ops")) {
            by.entry(i.to_string()).or_default().push(g);
        }
    }
    let expect: &[(&str, f64)] = &[("K1", 673.0), ("D1", 534.0), ("K3", 995.0)];
    for (inst, v) in &by {
        let Some(m) = mean(v) else { continue };
        match expect.iter().find(|(i, _)| i == inst) {
            Some((_, e)) => out.push(Check::approx(
                &format!("2794.rho.mean_group_ops.{inst}"),
                &format!("mean rho group operations over {} seeded targets", v.len()),
                m,
                *e,
                0.5,
            )),
            None => out.push(Check::note(&format!("2794.rho.mean_group_ops.{inst}"), &format!("{m:.0} over {} targets (no frozen expectation)", v.len()))),
        }
    }
}

pub fn run(dir: &str) -> Result<Vec<Check>, String> {
    let bijection = read_jsonl(&format!("{dir}/data/bijection.jsonl"))?;
    let staircase = read_jsonl(&format!("{dir}/data/staircase.jsonl"))?;
    let holdout = read_jsonl(&format!("{dir}/data/holdout.jsonl"))?;
    let bilinear = read_jsonl(&format!("{dir}/data/bilinear.jsonl"))?;
    let rho_rows = read_jsonl(&format!("{dir}/data/rho.jsonl"))?;

    let mut out = vec![];
    out.push(Check::note("2794.rows", &format!(
        "bijection {} / staircase {} / holdout {} / bilinear {} / rho {} rows read",
        bijection.len(), staircase.len(), holdout.len(), bilinear.len(), rho_rows.len()
    )));
    p1(&bijection, &mut out);
    // repeat_stable rows live in every phase file, not only the timing sweep
    let mut every: Vec<J> = staircase.clone();
    every.extend(holdout.iter().cloned());
    every.extend(bijection.iter().cloned());
    every.extend(bilinear.iter().cloned());
    repeat_stable(&every, &mut out);
    let mut timing: Vec<J> = staircase.clone();
    timing.extend(holdout.iter().cloned());
    p2(&timing, &mut out);
    p3(&timing, &mut out);
    p4(&bilinear, &mut out);
    rho(&rho_rows, &mut out);
    Ok(out)
}
