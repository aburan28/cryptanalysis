//! Reading the receipt rows back in, for the figure and the report tables.
//!
//! The rows this crate writes contain no nested objects, so a depth counter on
//! braces outside strings splits the `rows` array exactly; fields are read with
//! the tiny token reader in `json`. Every field is optional: a censored row
//! carries only its cell id, its status and a note, and the report must still
//! place it in the right column of the censor table.

use crate::json as j;

pub const SETS: [&str; 4] = ["kummer", "flat", "kernel", "random"];
pub const PRESENTATIONS: [&str; 2] = ["dense", "qrs"];
pub const SIZES: [u64; 3] = [4, 8, 16];
pub const ARITIES: [u64; 2] = [2, 3];

/// Split a JSON array of flat objects into per-object slices.
pub fn split_objects(src: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut depth = 0usize;
    let mut start = 0usize;
    let mut in_str = false;
    let mut escaped = false;
    for (i, ch) in src.char_indices() {
        if in_str {
            if escaped {
                escaped = false;
            } else if ch == '\\' {
                escaped = true;
            } else if ch == '"' {
                in_str = false;
            }
            continue;
        }
        match ch {
            '"' => in_str = true,
            '{' => {
                if depth == 0 {
                    start = i;
                }
                depth += 1;
            }
            '}' => {
                depth -= 1;
                if depth == 0 {
                    out.push(src[start..=i].to_string());
                }
            }
            _ => {}
        }
    }
    out
}

#[derive(Debug, Clone, Default)]
pub struct Row {
    pub cell: String,
    pub p: Option<u64>,
    pub m: Option<u64>,
    pub n: Option<u64>,
    pub set: Option<String>,
    pub pres: Option<String>,
    pub target: Option<String>,
    pub rep: Option<u64>,
    pub status: String,
    pub note: Option<String>,
    pub on_curve_count: Option<u64>,
    pub nvars: Option<u64>,
    pub n_eqs: Option<u64>,
    pub max_total_degree: Option<u64>,
    pub degree: Option<u64>,
    pub rounds: Option<u64>,
    pub lower_bound: bool,
    pub f4_complete: Option<bool>,
    pub width: Option<u64>,
    pub cols: Option<u64>,
    pub elapsed_s: Option<f64>,
    pub cpu_s: Option<f64>,
    pub exit_code: Option<i64>,
    pub input_sha256: Option<String>,
    pub oracle_rational: Option<u64>,
    pub oracle_closure: Option<u64>,
    pub oracle_vs_msolve: Option<String>,
    pub planted_found: Option<bool>,
    pub presentation_equivalence_ok: Option<bool>,
    pub on_curve_control_ok: Option<bool>,
}

fn opt_u64(o: &str, k: &str) -> Option<u64> {
    j::field_of(o, k).and_then(|s| s.parse().ok())
}

fn opt_f64(o: &str, k: &str) -> Option<f64> {
    j::field_of(o, k).and_then(|s| s.parse().ok())
}

fn opt_bool(o: &str, k: &str) -> Option<bool> {
    match j::field_of(o, k).as_deref() {
        Some("true") => Some(true),
        Some("false") => Some(false),
        _ => None,
    }
}

/// `p786433-m2-N4-random-dense-planted-r1` -> (786433, 2, 4, "random", "dense", "planted", 1).
/// The id has no hyphen inside a field, so a plain split is exact.
pub fn parse_cell_id(cell: &str) -> Option<(u64, u64, u64, String, String, String, u64)> {
    let parts: Vec<&str> = cell.split('-').collect();
    if parts.len() != 7 {
        return None;
    }
    let strip = |s: &str, pre: &str| s.strip_prefix(pre).map(str::to_string);
    let num = |s: &str, pre: &str| strip(s, pre).and_then(|t| t.parse().ok());
    Some((
        num(parts[0], "p")?,
        num(parts[1], "m")?,
        num(parts[2], "N")?,
        parts[3].to_string(),
        parts[4].to_string(),
        parts[5].to_string(),
        num(parts[6], "r")?,
    ))
}

impl Row {
    pub fn from_object(o: &str) -> Option<Row> {
        let cell = j::field_of(o, "cell")?;
        let (cp, cm, cn, cset, cpres, ctarget, crep) = match parse_cell_id(&cell) {
            Some((a, b, c, d, e, f, g)) => (Some(a), Some(b), Some(c), Some(d), Some(e), Some(f), Some(g)),
            None => (None, None, None, None, None, None, None),
        };
        Some(Row {
            cell: cell.clone(),
            p: opt_u64(o, "p").or(cp),
            m: opt_u64(o, "m").or(cm),
            n: opt_u64(o, "N").or(cn),
            set: j::field_of(o, "set").or(cset),
            pres: j::field_of(o, "presentation").or(cpres),
            target: j::field_of(o, "target_kind").or(ctarget),
            rep: opt_u64(o, "replicate").or(crep),
            status: j::field_of(o, "msolve_status").unwrap_or_default(),
            note: j::field_of(o, "note"),
            on_curve_count: opt_u64(o, "on_curve_count"),
            nvars: opt_u64(o, "nvars"),
            n_eqs: opt_u64(o, "n_equations"),
            max_total_degree: opt_u64(o, "system_max_total_degree"),
            degree: opt_u64(o, "solving_degree"),
            rounds: opt_u64(o, "f4_rounds"),
            lower_bound: opt_bool(o, "solving_degree_is_lower_bound").unwrap_or(false),
            f4_complete: opt_bool(o, "f4_complete"),
            width: opt_u64(o, "macaulay_width"),
            cols: opt_u64(o, "max_matrix_cols"),
            elapsed_s: opt_f64(o, "msolve_elapsed_s"),
            cpu_s: opt_f64(o, "msolve_cpu_s"),
            exit_code: j::field_of(o, "msolve_exit_code").and_then(|s| s.parse().ok()),
            input_sha256: j::field_of(o, "input_sha256"),
            oracle_rational: opt_u64(o, "oracle_rational_solutions"),
            oracle_closure: opt_u64(o, "oracle_closure_solutions"),
            oracle_vs_msolve: j::field_of(o, "oracle_vs_msolve"),
            planted_found: opt_bool(o, "planted_found_by_oracle"),
            presentation_equivalence_ok: opt_bool(o, "presentation_equivalence_ok"),
            on_curve_control_ok: opt_bool(o, "on_curve_control_ok"),
        })
    }

    /// Rows of a `results-summary.json` (or a bare `cells.jsonl`, line by line).
    pub fn from_summary(summary: &str) -> Vec<Row> {
        if summary.lines().count() > 1 && summary.contains("\"cell\"") && !summary.contains("\"rows\"") {
            return summary
                .lines()
                .filter(|l| l.trim().starts_with('{'))
                .filter_map(|l| Row::from_object(l.trim()))
                .collect();
        }
        let Some(idx) = summary.find("\"rows\"") else {
            return Vec::new();
        };
        split_objects(&summary[idx..])
            .iter()
            .filter_map(|o| Row::from_object(o))
            .collect()
    }

    pub fn solved(&self) -> bool {
        self.status == "ok"
    }
}

/// Median of a non-empty slice (upper of the two middles for even lengths).
pub fn median(v: &[u64]) -> Option<u64> {
    if v.is_empty() {
        return None;
    }
    let mut s = v.to_vec();
    s.sort_unstable();
    Some(s[s.len() / 2])
}

/// Median of a non-empty slice of floats.
pub fn median_f64(v: &[f64]) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    let mut s = v.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    Some(s[s.len() / 2])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cell_ids_parse_and_bad_ones_do_not() {
        let (p, m, n, set, pres, kind, rep) =
            parse_cell_id("p786433-m2-N4-random-dense-planted-r1").expect("a valid id");
        assert_eq!((p, m, n, rep), (786433, 2, 4, 1));
        assert_eq!((set.as_str(), pres.as_str(), kind.as_str()), ("random", "dense", "planted"));
        assert_eq!(parse_cell_id("nope"), None);
        assert_eq!(parse_cell_id("p1-m2-N3-a-b-c-r0-x"), None);
    }

    #[test]
    fn a_censored_row_is_placed_by_its_cell_id() {
        let o = crate::json::obj(&[
            crate::json::s("cell", "p5767169-m3-N4-kernel-qrs-planted-r0"),
            crate::json::s("msolve_status", "not_constructed"),
            crate::json::s("note", "x"),
        ]);
        let r = Row::from_object(&o).expect("row");
        assert_eq!(r.status, "not_constructed");
        assert_eq!((r.p, r.m, r.n), (Some(5767169), Some(3), Some(4)));
        assert_eq!((r.set.as_deref(), r.pres.as_deref(), r.target.as_deref(), r.rep), (Some("kernel"), Some("qrs"), Some("planted"), Some(0)));
        assert!(!r.solved());
        assert!(r.degree.is_none());
    }

    #[test]
    fn a_full_row_reads_every_field() {
        let o = crate::json::obj(&[
            crate::json::s("cell", "c"),
            crate::json::n("solving_degree", 6u64),
            crate::json::b("solving_degree_is_lower_bound", true),
            crate::json::n("macaulay_width", 100u64),
            crate::json::n("max_matrix_cols", 90u64),
            crate::json::f("msolve_elapsed_s", 1.5),
            crate::json::n("msolve_exit_code", 124i64),
            crate::json::s("oracle_vs_msolve", "censored"),
            crate::json::n("oracle_closure_solutions", 61u64),
            crate::json::s("msolve_status", "timeout"),
        ]);
        let r = Row::from_object(&o).expect("row");
        assert_eq!(r.degree, Some(6));
        assert!(r.lower_bound);
        assert_eq!((r.width, r.cols), (Some(100), Some(90)));
        assert_eq!(r.elapsed_s, Some(1.5));
        assert_eq!(r.exit_code, Some(124));
        assert_eq!(r.oracle_vs_msolve.as_deref(), Some("censored"));
        assert_eq!(r.oracle_closure, Some(61));
        assert!(r.f4_complete.is_none(), "rows written before the phase fields carry none");
    }

    #[test]
    fn medians() {
        assert_eq!(median(&[]), None);
        assert_eq!(median(&[5]), Some(5));
        assert_eq!(median(&[1, 9]), Some(9));
        assert_eq!(median(&[7, 1, 3]), Some(3));
        assert_eq!(median_f64(&[0.5, 0.25, 0.75]), Some(0.5));
    }
}
