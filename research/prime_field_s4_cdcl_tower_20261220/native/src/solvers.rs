//! External solver invocation (CaDiCaL, Kissat, msolve 0.11.0) with hard wall-clock timeout
//! and exact output/counter parsing.

use std::fs;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    Sat,
    Unsat,
    Timeout,
    Error,
}

impl Verdict {
    pub fn as_str(self) -> &'static str {
        match self {
            Verdict::Sat => "SAT",
            Verdict::Unsat => "UNSAT",
            Verdict::Timeout => "TIMEOUT",
            Verdict::Error => "ERROR",
        }
    }
}

#[derive(Clone, Debug)]
pub struct SatRunResult {
    pub verdict: Verdict,
    pub conflicts: u64,
    pub decisions: u64,
    pub propagations: u64,
    pub wall_us: u64,
    pub model: Vec<bool>,
}

#[derive(Clone, Debug)]
pub struct MsolveRunResult {
    pub verdict: Verdict,
    pub wall_us: u64,
    pub basis_len: usize,
}

fn run_with_timeout(
    program: &str,
    args: &[&str],
    timeout_s: u64,
) -> (Option<i32>, String, String, u64, bool) {
    let start = Instant::now();
    let mut child = Command::new(program)
        .args(args)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap_or_else(|e| panic!("Failed to spawn {program}: {e}"));

    let limit = Duration::from_secs(timeout_s);
    let mut timed_out = false;
    loop {
        match child.try_wait() {
            Ok(Some(_)) => break,
            Ok(None) => {
                if start.elapsed() >= limit {
                    let _ = child.kill();
                    timed_out = true;
                    break;
                }
                std::thread::sleep(Duration::from_millis(2));
            }
            Err(e) => panic!("try_wait failed for {program}: {e}"),
        }
    }
    let output = child
        .wait_with_output()
        .unwrap_or_else(|e| panic!("wait_with_output failed for {program}: {e}"));
    let wall_us = start.elapsed().as_micros() as u64;
    let stdout = String::from_utf8_lossy(&output.stdout).into_owned();
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    (output.status.code(), stdout, stderr, wall_us, timed_out)
}

fn temp_path(tag: &str, ext: &str) -> PathBuf {
    let mut p = std::env::temp_dir();
    let pid = std::process::id();
    p.push(format!("s4_cdcl_{pid}_{tag}.{ext}"));
    p
}

fn parse_sat_output(
    exit_code: Option<i32>,
    stdout: &str,
    timed_out: bool,
    wall_us: u64,
    num_vars: usize,
) -> SatRunResult {
    if timed_out {
        return SatRunResult {
            verdict: Verdict::Timeout,
            conflicts: 0,
            decisions: 0,
            propagations: 0,
            wall_us,
            model: Vec::new(),
        };
    }

    let mut verdict = match exit_code {
        Some(10) => Verdict::Sat,
        Some(20) => Verdict::Unsat,
        _ => Verdict::Error,
    };

    let mut conflicts = 0u64;
    let mut decisions = 0u64;
    let mut propagations = 0u64;
    let mut model = vec![false; num_vars + 1];

    for line in stdout.lines() {
        let trimmed = line.trim();
        if trimmed == "s SATISFIABLE" {
            verdict = Verdict::Sat;
        } else if trimmed == "s UNSATISFIABLE" {
            verdict = Verdict::Unsat;
        } else if let Some(rest) = trimmed.strip_prefix("v ") {
            for tok in rest.split_whitespace() {
                if let Ok(lit) = tok.parse::<i32>() {
                    if lit == 0 {
                        continue;
                    }
                    let var = lit.unsigned_abs() as usize;
                    if var <= num_vars {
                        model[var] = lit > 0;
                    }
                }
            }
        } else if let Some(rest) = trimmed.strip_prefix("c conflicts:") {
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(v) = tok.parse::<u64>() {
                    conflicts = v;
                }
            }
        } else if let Some(rest) = trimmed.strip_prefix("c decisions:") {
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(v) = tok.parse::<u64>() {
                    decisions = v;
                }
            }
        } else if let Some(rest) = trimmed.strip_prefix("c propagations:") {
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(v) = tok.parse::<u64>() {
                    propagations = v;
                }
            }
        }
    }

    SatRunResult {
        verdict,
        conflicts,
        decisions,
        propagations,
        wall_us,
        model,
    }
}

pub fn run_cadical(dimacs: &str, num_vars: usize, timeout_s: u64, tag: &str) -> SatRunResult {
    let path = temp_path(tag, "cnf");
    fs::write(&path, dimacs).expect("write cadical cnf");
    let path_str = path.to_str().unwrap();
    let (code, stdout, _stderr, wall_us, timed_out) =
        run_with_timeout("/usr/bin/cadical", &[path_str], timeout_s);
    let _ = fs::remove_file(&path);
    parse_sat_output(code, &stdout, timed_out, wall_us, num_vars)
}

pub fn run_kissat(dimacs: &str, num_vars: usize, timeout_s: u64, tag: &str) -> SatRunResult {
    let path = temp_path(tag, "cnf");
    fs::write(&path, dimacs).expect("write kissat cnf");
    let path_str = path.to_str().unwrap();
    let (code, stdout, _stderr, wall_us, timed_out) =
        run_with_timeout("/usr/bin/kissat", &[path_str], timeout_s);
    let _ = fs::remove_file(&path);
    parse_sat_output(code, &stdout, timed_out, wall_us, num_vars)
}

pub fn run_msolve(msolve_input: &str, timeout_s: u64, tag: &str) -> MsolveRunResult {
    let in_path = temp_path(tag, "ms");
    let out_path = temp_path(tag, "msout");
    fs::write(&in_path, msolve_input).expect("write msolve input");
    let in_str = in_path.to_str().unwrap();
    let out_str = out_path.to_str().unwrap();
    let (code, _stdout, _stderr, wall_us, timed_out) = run_with_timeout(
        "/home/adamburan/.local/bin/msolve",
        &["-g", "2", "-t", "1", "-f", in_str, "-o", out_str],
        timeout_s,
    );
    let content = fs::read_to_string(&out_path).unwrap_or_default();
    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);

    if timed_out {
        return MsolveRunResult {
            verdict: Verdict::Timeout,
            wall_us,
            basis_len: 0,
        };
    }
    if code != Some(0) || content.is_empty() {
        return MsolveRunResult {
            verdict: Verdict::Error,
            wall_us,
            basis_len: 0,
        };
    }

    let body: String = content
        .lines()
        .filter(|l| !l.trim_start().starts_with('#'))
        .collect::<Vec<_>>()
        .join("")
        .replace(char::is_whitespace, "");

    if body == "[1]:" || body == "[1]" {
        MsolveRunResult {
            verdict: Verdict::Unsat,
            wall_us,
            basis_len: 1,
        }
    } else if body.starts_with('[') && (body.ends_with("]:") || body.ends_with(']')) {
        let basis_len = body.matches(',').count() + 1;
        MsolveRunResult {
            verdict: Verdict::Sat,
            wall_us,
            basis_len,
        }
    } else {
        MsolveRunResult {
            verdict: Verdict::Error,
            wall_us,
            basis_len: 0,
        }
    }
}
