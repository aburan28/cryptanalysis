#![forbid(unsafe_code)]

use crate::bool_poly::BoolSystem;
use std::fs;
use std::path::Path;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

#[derive(Clone, Debug)]
pub struct MsolveResult {
    pub status: String, // "ok" | "timeout" | "error"
    pub max_deg_f4: Option<usize>,
    pub step_degrees: Vec<usize>,
    pub num_steps: usize,
    pub ideal_is_unit: Option<bool>,
    pub wall_ms: f64,
}

/// Write a Boolean system in `msolve 0.11.0` input format (with `boolean` ring).
fn write_msolve_input(sys: &BoolSystem, path: &Path) -> std::io::Result<()> {
    let mut out = String::with_capacity(sys.eqs.len() * 256);
    // Line 1: variable names
    for i in 0..sys.nb {
        if i > 0 {
            out.push(',');
        }
        out.push('v');
        out.push_str(&i.to_string());
    }
    out.push('\n');
    // Line 2: boolean ring over GF(2)
    out.push_str("boolean\n");
    // Lines 3..: polynomials separated by comma
    let mut emitted = 0usize;
    for eq in &sys.eqs {
        if eq.is_zero() {
            continue;
        }
        if emitted > 0 {
            out.push_str(",\n");
        }
        for (ti, &m) in eq.terms.iter().enumerate() {
            if ti > 0 {
                out.push('+');
            }
            if m == 0 {
                out.push('1');
            } else {
                let mut cur = m;
                let mut first = true;
                while cur != 0 {
                    let v = cur.trailing_zeros() as usize;
                    if !first {
                        out.push('*');
                    }
                    out.push('v');
                    out.push_str(&v.to_string());
                    first = false;
                    cur &= cur - 1;
                }
            }
        }
        emitted += 1;
    }
    out.push('\n');
    fs::write(path, out)
}

/// Run `msolve -g 1 -v 2 -t 4` with a strict bounded timeout and parse F4 step degrees.
pub fn run_msolve_f4(sys: &BoolSystem, scratch_dir: &Path, tag: &str, timeout_s: u64) -> MsolveResult {
    let in_path = scratch_dir.join(format!("msolve_{tag}.in"));
    let out_path = scratch_dir.join(format!("msolve_{tag}.out"));
    if write_msolve_input(sys, &in_path).is_err() {
        return MsolveResult {
            status: "error".to_string(),
            max_deg_f4: None,
            step_degrees: Vec::new(),
            num_steps: 0,
            ideal_is_unit: None,
            wall_ms: 0.0,
        };
    }

    let t0 = Instant::now();
    let child_res = Command::new("msolve")
        .arg("-g")
        .arg("1")
        .arg("-v")
        .arg("2")
        .arg("-t")
        .arg("2")
        .arg("-f")
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn();

    let mut child = match child_res {
        Ok(c) => c,
        Err(_) => {
            let _ = fs::remove_file(&in_path);
            return MsolveResult {
                status: "error".to_string(),
                max_deg_f4: None,
                step_degrees: Vec::new(),
                num_steps: 0,
                ideal_is_unit: None,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
            };
        }
    };

    let deadline = Duration::from_secs(timeout_s);
    let mut timed_out = false;
    loop {
        match child.try_wait() {
            Ok(Some(_)) => break,
            Ok(None) => {
                if t0.elapsed() >= deadline {
                    let _ = child.kill();
                    let _ = child.wait();
                    timed_out = true;
                    break;
                }
                std::thread::sleep(Duration::from_millis(10));
            }
            Err(_) => {
                let _ = child.kill();
                let _ = child.wait();
                timed_out = true;
                break;
            }
        }
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

    if timed_out {
        let _ = fs::remove_file(&in_path);
        let _ = fs::remove_file(&out_path);
        return MsolveResult {
            status: "timeout".to_string(),
            max_deg_f4: None,
            step_degrees: Vec::new(),
            num_steps: 0,
            ideal_is_unit: None,
            wall_ms,
        };
    }

    let output = match child.wait_with_output() {
        Ok(o) => o,
        Err(_) => {
            let _ = fs::remove_file(&in_path);
            let _ = fs::remove_file(&out_path);
            return MsolveResult {
                status: "error".to_string(),
                max_deg_f4: None,
                step_degrees: Vec::new(),
                num_steps: 0,
                ideal_is_unit: None,
                wall_ms,
            };
        }
    };

    let combined = format!(
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    let step_degrees = parse_msolve_step_degrees(&combined);
    let max_deg_f4 = step_degrees.iter().copied().max();
    let num_steps = step_degrees.len();

    let ideal_is_unit = fs::read_to_string(&out_path).ok().map(|txt| {
        let t = txt.trim();
        t == "[1]:" || t.contains("\n1\n") || t == "1" || t.starts_with("1,") || t.contains("[-1]")
    });

    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);

    MsolveResult {
        status: if output.status.success() {
            "ok".to_string()
        } else {
            "error".to_string()
        },
        max_deg_f4,
        step_degrees,
        num_steps,
        ideal_is_unit,
        wall_ms,
    }
}

/// Parse msolve `-v 2` F4 step lines (e.g. `   3    12 ...` after the `deg   sel ...` table header).
fn parse_msolve_step_degrees(log: &str) -> Vec<usize> {
    let mut degrees = Vec::new();
    let mut in_table = false;
    for line in log.lines() {
        let trimmed = line.trim();
        if trimmed.starts_with("deg") && (trimmed.contains("sel") || trimmed.contains("pairs")) {
            in_table = true;
            continue;
        }
        if in_table {
            if trimmed.starts_with("---") || trimmed.is_empty() {
                continue;
            }
            // Table ends when line does not start with an integer
            let mut parts = trimmed.split_whitespace();
            if let Some(first) = parts.next() {
                if let Ok(deg) = first.parse::<usize>() {
                    // Confirm second token is also numeric (sel/pairs count)
                    if let Some(second) = parts.next() {
                        if second.parse::<usize>().is_ok() {
                            degrees.push(deg);
                            continue;
                        }
                    }
                }
            }
            if !degrees.is_empty() {
                in_table = false;
            }
        }
    }
    degrees
}
