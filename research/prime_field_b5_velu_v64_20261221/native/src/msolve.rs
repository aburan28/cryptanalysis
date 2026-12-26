//! Driver and `-v 2` F4 log parser for `~/.local/bin/msolve`.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

#[derive(Debug, Clone)]
pub struct MsolveRunResult {
    pub status: String, // "ok", "timeout", "error"
    pub exit_code: i32,
    pub f4_complete: bool,
    pub is_sat: Option<bool>,
    pub d_wall: u32,
    pub max_f4_cols: u64,
    pub max_f4_rows: u64,
    pub f4_rounds: usize,
    pub pairs_reduced: u64,
    pub rows_reduced: u64,
    pub zero_reductions: u64,
    pub basis_size: u64,
    pub degree_of_ideal: Option<u64>,
    pub msolve_elapsed_s: f64,
    pub wall_s: f64,
    /// Estimated F4 linear-algebra row-operation proxy (`rows_reduced * max_f4_cols`).
    pub est_f4_row_col_ops: u64,
}

pub fn resolve_msolve_bin() -> String {
    if let Ok(home) = std::env::var("HOME") {
        let cand = PathBuf::from(home).join(".local/bin/msolve");
        if cand.is_file() {
            return cand.to_string_lossy().into_owned();
        }
    }
    "msolve".to_string()
}

fn parse_first_gb_block(log: &str) -> &str {
    const HDR: &str = "--------------- INPUT DATA ---------------";
    let starts: Vec<usize> = log.match_indices(HDR).map(|(i, _)| i).collect();
    if starts.is_empty() {
        log
    } else if starts.len() == 1 {
        &log[starts[0]..]
    } else {
        &log[starts[0]..starts[1]]
    }
}

fn parse_f4_rounds(block: &str) -> (usize, u32, u64, u64) {
    let mut rounds = 0usize;
    let mut max_deg = 0u32;
    let mut max_cols = 0u64;
    let mut rows_at_max_cols = 0u64;
    for line in block.lines() {
        let t: Vec<&str> = line.split_whitespace().collect();
        if t.len() < 6 || t[4] != "x" {
            continue;
        }
        let (Ok(deg), Ok(rows), Ok(cols)) = (
            t[0].parse::<u32>(),
            t[3].parse::<u64>(),
            t[5].parse::<u64>(),
        ) else {
            continue;
        };
        rounds += 1;
        max_deg = max_deg.max(deg);
        if cols >= max_cols {
            max_cols = cols;
            rows_at_max_cols = rows;
        }
    }
    (rounds, max_deg, max_cols, rows_at_max_cols)
}

fn parse_labelled_u64(block: &str, label: &str) -> Option<u64> {
    for line in block.lines() {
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

fn parse_labelled_f64(block: &str, label: &str) -> Option<f64> {
    for line in block.lines() {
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

fn f4_block_complete(block: &str) -> bool {
    if let Some(pos) = block.find("reduce final basis") {
        block[pos..].contains("overall(elapsed)")
    } else {
        false
    }
}

/// Decide SAT/UNSAT from `msolve` output:
/// - In `-g 2` mode, the reduced Groebner basis is `[1]` (contains no declared variable name) iff UNSAT over `bar(F_p)`.
/// - In default parametrization mode, `[-1]` indicates UNSAT over `bar(F_p)`.
fn parse_is_sat(output_text: &str, var_names: &[String], gb_only: bool) -> Option<bool> {
    let body: String = output_text
        .lines()
        .filter(|line| !line.trim_start().starts_with('#'))
        .collect::<Vec<&str>>()
        .join("\n");
    let trimmed = body.trim();
    if trimmed.is_empty() {
        return None;
    }
    if !gb_only {
        if trimmed.starts_with("[-1]") {
            return Some(false);
        }
        return Some(true);
    }
    if trimmed.starts_with("[1]") || trimmed == "1" {
        return Some(false);
    }
    let has_var = var_names.iter().any(|name| contains_identifier(trimmed, name));
    Some(has_var)
}

fn contains_identifier(haystack: &str, ident: &str) -> bool {
    let hb = haystack.as_bytes();
    let ib = ident.as_bytes();
    if ib.is_empty() || hb.len() < ib.len() {
        return false;
    }
    for start in 0..=(hb.len() - ib.len()) {
        if &hb[start..start + ib.len()] == ib {
            let before_ok = start == 0 || !is_ident_char(hb[start - 1]);
            let after_ok = start + ib.len() == hb.len() || !is_ident_char(hb[start + ib.len()]);
            if before_ok && after_ok {
                return true;
            }
        }
    }
    false
}

fn is_ident_char(b: u8) -> bool {
    b.is_ascii_alphanumeric() || b == b'_'
}

/// Invoke `msolve` on `input_ms` (`gb_only = true` passes `-g 2 -v 2 -t 1`; `gb_only = false` passes `-v 2 -t 1`).
#[allow(clippy::too_many_arguments)]
pub fn run_msolve_system(
    msolve_bin: &str,
    input_ms: &str,
    var_names: &[String],
    workdir: &Path,
    stem: &str,
    gb_only: bool,
    timeout_s: u64,
    mem_kb: u64,
) -> std::io::Result<MsolveRunResult> {
    std::fs::create_dir_all(workdir)?;
    let in_path = workdir.join(format!("{}.ms", stem));
    let out_path = workdir.join(format!("{}.out", stem));
    {
        let mut fh = std::fs::File::create(&in_path)?;
        fh.write_all(input_ms.as_bytes())?;
    }
    let g_flag = if gb_only { "-g 2 " } else { "" };
    let cmd = format!(
        "ulimit -v {}; exec timeout {} {} {}-v 2 -t 1 -f {} -o {}",
        mem_kb,
        timeout_s,
        msolve_bin,
        g_flag,
        in_path.display(),
        out_path.display()
    );
    let t0 = Instant::now();
    let output = Command::new("bash").arg("-c").arg(&cmd).output()?;
    let wall_s = t0.elapsed().as_secs_f64();
    let exit_code = output.status.code().unwrap_or(-1);

    let mut log = String::from_utf8_lossy(&output.stdout).into_owned();
    log.push_str(&String::from_utf8_lossy(&output.stderr));

    let first_block = parse_first_gb_block(&log);
    let (f4_rounds, d_wall, max_f4_cols, max_f4_rows) = parse_f4_rounds(first_block);
    let f4_complete = f4_block_complete(first_block);
    let pairs_reduced = parse_labelled_u64(first_block, "#pairs reduced").unwrap_or(0);
    let rows_reduced = parse_labelled_u64(first_block, "#rows reduced").unwrap_or(0);
    let zero_reductions = parse_labelled_u64(first_block, "#zero reductions").unwrap_or(0);
    let basis_size = parse_labelled_u64(first_block, "size of basis").unwrap_or(0);
    let msolve_elapsed_s = parse_labelled_f64(first_block, "overall(elapsed)").unwrap_or(wall_s);
    let degree_of_ideal = parse_labelled_u64(&log, "degree of ideal");

    let status = match exit_code {
        0 => "ok",
        124 => "timeout",
        _ => "error",
    }
    .to_string();

    let out_text = std::fs::read_to_string(&out_path).unwrap_or_default();
    let _ = std::fs::remove_file(&in_path);
    let _ = std::fs::remove_file(&out_path);

    let is_sat = if exit_code == 0 {
        parse_is_sat(&out_text, var_names, gb_only)
    } else {
        None
    };

    Ok(MsolveRunResult {
        status,
        exit_code,
        f4_complete,
        is_sat,
        d_wall,
        max_f4_cols,
        max_f4_rows,
        f4_rounds,
        pairs_reduced,
        rows_reduced,
        zero_reductions,
        basis_size,
        degree_of_ideal,
        msolve_elapsed_s,
        wall_s,
        est_f4_row_col_ops: rows_reduced.saturating_mul(max_f4_cols),
    })
}

/// Ordinary least-squares slope of `ys` against `xs` (`xs.len() == ys.len() >= 2`).
pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    assert!(xs.len() >= 2);
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den == 0.0 { 0.0 } else { num / den }
}
