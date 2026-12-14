//! Thin driver for msolve 0.9.4, the allowed external Groebner baseline.
//!
//! Every cell is run as
//! `bash -c "ulimit -v <kb>; exec timeout <s> msolve -f IN -o OUT -v 2 -t 1"`
//! so a cell that exceeds the frozen budget is *censored*, never dropped.
//! All metrics below are read from msolve's own `-v 2` report:
//!
//! * `solving_degree` = the largest `deg` column over all F4 rounds, i.e. the
//!   highest degree at which a matrix was reduced. A run that was censored
//!   reports the largest degree it reached as a **lower bound**, never a value.
//! * `macaulay_width` = the largest column count over all rounds.
//! * `max_matrix` = the round with the largest row x column product.

use std::io::Write;
use std::path::Path;
use std::process::Command;

#[derive(Debug, Clone, Default)]
pub struct MsolveReport {
    pub status: String,
    pub exit_code: i32,
    pub rounds: usize,
    pub solving_degree: u32,
    pub solving_degree_is_lower_bound: bool,
    pub macaulay_width: u64,
    pub max_matrix_rows: u64,
    pub max_matrix_cols: u64,
    pub basis_size: u64,
    pub basis_terms: u64,
    pub pairs_reduced: u64,
    pub rows_reduced: u64,
    pub zero_reductions: u64,
    pub elapsed_s: f64,
    pub cpu_s: f64,
    /// Degree of the eliminating polynomial of msolve's rational
    /// parametrisation, read from the `-o` file: the number of solutions in the
    /// algebraic closure for a radical ideal in shape position. `None` when the
    /// output file is empty or is not a parametrisation.
    pub parametrisation_degree: Option<u64>,
    /// `degree of ideal` from msolve's own COMPUTATIONAL DATA block: the number
    /// of solutions in the algebraic closure with multiplicity. This is present
    /// for every solved cell, including the ones whose `-o` file msolve leaves
    /// empty, so it is the primary cross-check against the exact oracle.
    pub degree_of_ideal: Option<u64>,
    /// `deg. sqfr. elim. pol.`: the number of *distinct* closure solutions.
    pub squarefree_elim_degree: Option<u64>,
    pub output_kind: String,
    pub raw_log: String,
}

fn parse_rounds(log: &str) -> (usize, u32, u64, u64, u64) {
    let mut rounds = 0usize;
    let mut max_deg = 0u32;
    let mut max_cols = 0u64;
    let (mut br, mut bc) = (0u64, 0u64);
    for line in log.lines() {
        // "  4       1       1       2 x 5          60.00%  ..."
        let t: Vec<&str> = line.split_whitespace().collect();
        if t.len() < 6 || t[4] != "x" {
            continue;
        }
        let (deg, rows, cols) = match (
            t[0].parse::<u32>(),
            t[3].parse::<u64>(),
            t[5].parse::<u64>(),
        ) {
            (Ok(d), Ok(r), Ok(c)) => (d, r, c),
            _ => continue,
        };
        rounds += 1;
        max_deg = max_deg.max(deg);
        max_cols = max_cols.max(cols);
        if rows.saturating_mul(cols) > br.saturating_mul(bc) {
            br = rows;
            bc = cols;
        }
    }
    (rounds, max_deg, max_cols, br, bc)
}

fn parse_labelled(log: &str, label: &str) -> Option<u64> {
    for line in log.lines() {
        let line = line.trim();
        if let Some(rest) = line.strip_prefix(label) {
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(v) = tok.parse::<u64>() {
                    return Some(v);
                }
            }
        }
    }
    None
}

fn parse_time(log: &str, label: &str) -> Option<f64> {
    for line in log.lines() {
        let line = line.trim();
        if let Some(rest) = line.strip_prefix(label) {
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(v) = tok.parse::<f64>() {
                    return Some(v);
                }
            }
        }
    }
    None
}

/// Read the degree of the eliminating polynomial out of msolve's prime-field
/// rational parametrisation. The payload has the shape
/// `[0, [p, nvars, deg, ['x',..], [..], [1, [[D, [c0,..,cD]], ...]]]]`,
/// and `D` is the first integer that appears after the linear-form vector.
pub fn parse_parametrisation_degree(out: &str) -> (Option<u64>, String) {
    let s = out.trim();
    if s.is_empty() {
        return (None, "empty".into());
    }
    if s.starts_with("[-1]") {
        return (None, "no_solution".into());
    }
    // Positive dimension is reported as [1, nvars, -1, []].
    if s.contains(", -1,") || s.contains(",-1,") {
        return (None, "positive_dimension".into());
    }
    // After the variable-name list and the linear form, the next construct is
    // [1, [[D, [..]], ...]]; find "[1," that follows the "]," closing the
    // linear form, then read the integer after the next "[[".
    let Some(idx) = s.find("']") else {
        return (None, "unparsed".into());
    };
    let tail = &s[idx..];
    let Some(dd) = tail.find("[[") else {
        return (None, "unparsed".into());
    };
    let after = &tail[dd + 2..];
    let num: String = after.chars().take_while(|c| c.is_ascii_digit()).collect();
    match num.parse::<u64>() {
        Ok(d) => (Some(d), "parametrisation".into()),
        Err(_) => (None, "unparsed".into()),
    }
}

/// Run one cell. `mem_kb` caps address space, `timeout_s` wall time.
#[allow(clippy::too_many_arguments)]
pub fn run_cell(
    msolve_bin: &str,
    input: &str,
    workdir: &Path,
    stem: &str,
    timeout_s: u64,
    mem_kb: u64,
) -> std::io::Result<MsolveReport> {
    std::fs::create_dir_all(workdir)?;
    let in_path = workdir.join(format!("{stem}.ms"));
    let out_path = workdir.join(format!("{stem}.out"));
    {
        let mut fh = std::fs::File::create(&in_path)?;
        fh.write_all(input.as_bytes())?;
    }
    let cmd = format!(
        "ulimit -v {mem_kb}; exec timeout {timeout_s} {msolve_bin} -f {} -o {} -v 2 -t 1",
        in_path.display(),
        out_path.display()
    );
    let out = Command::new("bash").arg("-c").arg(&cmd).output()?;
    let exit_code = out.status.code().unwrap_or(-1);
    let mut log = String::from_utf8_lossy(&out.stdout).into_owned();
    log.push_str(&String::from_utf8_lossy(&out.stderr));

    let (rounds, max_deg, max_cols, br, bc) = parse_rounds(&log);
    let status = match exit_code {
        0 => "ok",
        124 => "timeout",
        _ => "error",
    }
    .to_string();
    let censored = status != "ok";

    let solution_text = std::fs::read_to_string(&out_path).unwrap_or_default();
    let (pdeg, okind) = if censored {
        (None, status.clone())
    } else {
        parse_parametrisation_degree(&solution_text)
    };

    Ok(MsolveReport {
        status,
        exit_code,
        rounds,
        solving_degree: max_deg,
        solving_degree_is_lower_bound: censored,
        macaulay_width: max_cols,
        max_matrix_rows: br,
        max_matrix_cols: bc,
        basis_size: parse_labelled(&log, "size of basis").unwrap_or(0),
        basis_terms: parse_labelled(&log, "#terms in basis").unwrap_or(0),
        pairs_reduced: parse_labelled(&log, "#pairs reduced").unwrap_or(0),
        rows_reduced: parse_labelled(&log, "#rows reduced").unwrap_or(0),
        zero_reductions: parse_labelled(&log, "#zero reductions").unwrap_or(0),
        elapsed_s: parse_time(&log, "overall(elapsed)").unwrap_or(f64::NAN),
        cpu_s: parse_time(&log, "overall(cpu)").unwrap_or(f64::NAN),
        parametrisation_degree: pdeg,
        degree_of_ideal: if censored { None } else { parse_labelled(&log, "degree of ideal") },
        squarefree_elim_degree: if censored {
            None
        } else {
            parse_labelled(&log, "deg. sqfr. elim. pol.")
        },
        output_kind: okind,
        raw_log: log,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLE: &str = r#"
deg     sel   pairs        mat          density            new data         time(rd)
------------------------------------------------------------------------------------
  4       1       1       2 x 5          60.00%        1 new       0 zero         0.00 | 0.00
  6       3       7      12 x 41         70.00%        2 new       1 zero         0.01 | 0.01
  5       2       3       4 x 6          54.17%        0 new       1 zero         0.00 | 0.00
------------------------------------------------------------------------------------
reduce final basis        4 x 10         35.00%        4 new       0 zero         0.00 | 0.00
---------------- TIMINGS ----------------
overall(elapsed)        1.23 sec
overall(cpu)            1.25 sec
---------- COMPUTATIONAL DATA -----------
size of basis                     4
#terms in basis                  14
#pairs reduced                    3
#GM criterion                     3
#rows reduced                    10
#zero reductions                  1
"#;

    #[test]
    fn round_table_is_parsed() {
        let (rounds, deg, cols, r, c) = parse_rounds(SAMPLE);
        assert_eq!(rounds, 3, "the 'reduce final basis' line has no degree column");
        assert_eq!(deg, 6);
        assert_eq!(cols, 41);
        assert_eq!((r, c), (12, 41));
    }

    const DEGREE_BLOCK: &str = r#"
---------- COMPUTATIONAL DATA -----------
degree of ideal                   6
#dense rows                       3
deg. elim. pol.                   6
deg. sqfr. elim. pol.             2
-----------------------------------------
"#;

    #[test]
    fn degree_of_ideal_and_squarefree_degree_are_parsed() {
        // These are the fields msolve reports even when it leaves the `-o`
        // file empty, which is what happens on the chained m = 3 cells.
        assert_eq!(parse_labelled(DEGREE_BLOCK, "degree of ideal"), Some(6));
        assert_eq!(parse_labelled(DEGREE_BLOCK, "deg. sqfr. elim. pol."), Some(2));
        assert_eq!(parse_labelled(DEGREE_BLOCK, "deg. elim. pol."), Some(6));
    }

    #[test]
    fn labelled_fields_are_parsed() {
        assert_eq!(parse_labelled(SAMPLE, "size of basis"), Some(4));
        assert_eq!(parse_labelled(SAMPLE, "#zero reductions"), Some(1));
        assert_eq!(parse_labelled(SAMPLE, "nope"), None);
        assert_eq!(parse_time(SAMPLE, "overall(elapsed)"), Some(1.23));
    }

    #[test]
    fn parametrisation_degree_is_read() {
        let out = "[0, [786433, \n2, \n1, \n['x', 'y'],\n[0, 1],\n[1,\n[[1,\n[786430, 1]],\n[0,\n[1]],\n[\n[[0,\n[786431]]]\n]]]]]:";
        let (d, kind) = parse_parametrisation_degree(out);
        assert_eq!(d, Some(1));
        assert_eq!(kind, "parametrisation");
        assert_eq!(parse_parametrisation_degree("[-1]:").0, None);
        assert_eq!(parse_parametrisation_degree("[-1]:").1, "no_solution");
        assert_eq!(parse_parametrisation_degree("").1, "empty");
    }
}
