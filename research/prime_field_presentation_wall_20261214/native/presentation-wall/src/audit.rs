//! Censor audit. The first sweep's driver labelled every non-`ok` row
//! `timeout` and flagged its degree as a lower bound. The retained msolve logs
//! say more: in several of those cells F4 had already finished and only msolve's
//! rational-parametrisation post-processing was cut off, in which case the
//! solving degree and the Macaulay width are final and only the cost is
//! censored. This module reclassifies a row from its own phase fields (rows
//! written by the current driver) or, failing that, from its retained log, and
//! states the construction-censor reason of a `not_constructed` row from the
//! on-curve count that its sibling cells recorded for the same base.

use crate::msolve;
use crate::rows::Row;
use std::path::Path;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Phase {
    /// msolve exited 0 within both caps.
    NotCensored,
    /// msolve was killed after F4 (and possibly FGLM) completed: the solving
    /// degree and the Macaulay width are final; the msolve cost and the
    /// parametrisation are censored.
    F4CompleteCostCensored,
    /// msolve was killed inside F4: the reached degree and width are lower bounds.
    F4Interrupted,
    /// The cell has no system at all.
    NotConstructed,
    /// msolve exited with a code the driver does not classify.
    Error,
}

impl Phase {
    pub fn degree_is_exact(&self) -> bool {
        matches!(self, Phase::NotCensored | Phase::F4CompleteCostCensored)
    }
    pub fn marker(&self) -> &'static str {
        match self {
            Phase::NotCensored => "",
            Phase::F4CompleteCostCensored => "†",
            Phase::F4Interrupted => "+",
            Phase::NotConstructed => "n/a",
            Phase::Error => "!",
        }
    }
}

/// Read `<logs>/<cell>.log` when it exists.
pub fn retained_log(logs: &Path, cell: &str) -> Option<String> {
    std::fs::read_to_string(logs.join(format!("{cell}.log"))).ok()
}

/// Classify a row. `logs` is the directory of retained msolve logs (the
/// `msolve/` folder of the sweep); it is consulted only for rows that carry no
/// `f4_complete` field, i.e. rows written by the first sweep's driver.
pub fn phase_of(row: &Row, logs: &Path) -> Phase {
    match row.status.as_str() {
        "ok" => Phase::NotCensored,
        "not_constructed" => Phase::NotConstructed,
        "timeout" => {
            let f4_done = match row.f4_complete {
                Some(b) => b,
                None => retained_log(logs, &row.cell).map(|l| msolve::f4_complete(&l)).unwrap_or(false),
            };
            if f4_done {
                Phase::F4CompleteCostCensored
            } else {
                Phase::F4Interrupted
            }
        }
        _ => Phase::Error,
    }
}

/// `degree of ideal` from the retained log, for the oracle cross-check of a
/// cost-censored row (the first sweep's driver dropped it for every non-`ok` row).
pub fn log_degree_of_ideal(row: &Row, logs: &Path) -> Option<u64> {
    let log = retained_log(logs, &row.cell)?;
    for line in log.lines() {
        let line = line.trim();
        if let Some(rest) = line.strip_prefix("degree of ideal") {
            if let Some(v) = rest.split_whitespace().next().and_then(|t| t.parse().ok()) {
                return Some(v);
            }
        }
    }
    None
}

/// The Gröbner-basis computations of a row's retained log, when the log is
/// present. Empty when there is no log for the cell.
pub fn blocks_of(row: &Row, logs: &Path) -> Vec<msolve::BasisBlock> {
    retained_log(logs, &row.cell).map(|l| msolve::basis_blocks(&l)).unwrap_or_default()
}

/// Why a `not_constructed` row has no system. Derived from the sibling rows
/// that share the cell's base (same `p`, `N`, set and replicate): if every
/// sibling records `on_curve_count = k < 2` for a planted cell, no planted
/// target exists. Falls back to the row's own note.
pub fn construction_reason(row: &Row, all: &[Row], note: &str) -> String {
    if row.status != "not_constructed" {
        return String::new();
    }
    let Some((_, _, n, set, _, _, rep)) = crate::rows::parse_cell_id(&row.cell) else {
        return note.to_string();
    };
    let counts: Vec<u64> = all
        .iter()
        .filter(|r| {
            r.p == row.p
                && r.n == Some(n)
                && r.set.as_deref() == Some(set.as_str())
                && r.rep == Some(rep)
                && r.on_curve_count.is_some()
        })
        .filter_map(|r| r.on_curve_count)
        .collect();
    if !counts.is_empty() && counts.iter().all(|&c| c < 2) {
        let k = counts[0];
        format!(
            "the base has {k} of {n} abscissae on the measured curve (sibling rows' `on_curve_count`), so no planted target with summands in V exists"
        )
    } else {
        note.to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::json as j;

    fn row(status: &str, f4: Option<bool>) -> Row {
        let mut fields = vec![
            j::s("cell", "p1-m2-N4-random-qrs-planted-r0"),
            j::s("msolve_status", status),
        ];
        if let Some(b) = f4 {
            fields.push(j::b("f4_complete", b));
        }
        Row::from_object(&j::obj(&fields)).expect("row")
    }

    fn tmpdir(name: &str, log: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("preswall-audit-{name}"));
        std::fs::create_dir_all(&d).unwrap();
        std::fs::write(d.join("p1-m2-N4-random-qrs-planted-r0.log"), log).unwrap();
        d
    }

    const AFTER_F4: &str = "  6       3       7      12 x 41\nreduce final basis        4 x 10\n---------------- TIMINGS ----------------\noverall(elapsed)       33.83 sec\nfglm steps\nStaircase is not generic\n";
    const IN_F4: &str = "  4       1       1       2 x 5\n  6       3       7      12 x 41";

    #[test]
    fn phase_from_the_row_or_the_retained_log() {
        // Current driver rows carry the phase themselves.
        assert_eq!(phase_of(&row("timeout", Some(true)), Path::new("/nonexistent")), Phase::F4CompleteCostCensored);
        assert_eq!(phase_of(&row("timeout", Some(false)), Path::new("/nonexistent")), Phase::F4Interrupted);
        assert_eq!(phase_of(&row("ok", None), Path::new("/nonexistent")), Phase::NotCensored);
        assert_eq!(phase_of(&row("not_constructed", None), Path::new("/nonexistent")), Phase::NotConstructed);
        // First-sweep rows do not: the retained log decides.
        let d = tmpdir("after", AFTER_F4);
        assert_eq!(phase_of(&row("timeout", None), &d), Phase::F4CompleteCostCensored);
        let d = tmpdir("in", IN_F4);
        assert_eq!(phase_of(&row("timeout", None), &d), Phase::F4Interrupted);
        // No log and no field: conservative, a lower bound.
        assert_eq!(phase_of(&row("timeout", None), Path::new("/nonexistent")), Phase::F4Interrupted);
        assert!(Phase::F4CompleteCostCensored.degree_is_exact());
        assert!(!Phase::F4Interrupted.degree_is_exact());
    }

    #[test]
    fn degree_of_ideal_is_recovered_from_the_log() {
        let doi = format!("{AFTER_F4}---------- COMPUTATIONAL DATA -----------\ndegree of ideal                  61\n");
        let d = tmpdir("doi", &doi);
        assert_eq!(log_degree_of_ideal(&row("timeout", None), &d), Some(61));
        let d = tmpdir("doi2", IN_F4);
        assert_eq!(log_degree_of_ideal(&row("timeout", None), &d), None);
    }

    #[test]
    fn construction_reason_comes_from_sibling_on_curve_counts() {
        let mk = |cell: &str, occ: u64| {
            Row::from_object(&j::obj(&[
                j::s("cell", cell),
                j::n("on_curve_count", occ),
                j::s("msolve_status", "ok"),
            ]))
            .unwrap()
        };
        let censored = row("not_constructed", None);
        let siblings = vec![
            mk("p1-m2-N4-random-dense-random-r0", 0),
            mk("p1-m2-N4-random-qrs-random-r0", 0),
        ];
        let why = construction_reason(&censored, &siblings, "generic note");
        assert!(why.contains("0 of 4 abscissae"), "{why}");
        assert!(!why.contains("generic"));
        // A base with enough on-curve points: the sibling evidence does not
        // explain the censor, so the row's own note stands.
        let siblings = vec![mk("p1-m2-N4-random-dense-random-r0", 3)];
        assert_eq!(construction_reason(&censored, &siblings, "generic note"), "generic note");
        assert_eq!(construction_reason(&row("ok", None), &[], "x"), "");
    }
}
