#![forbid(unsafe_code)]

use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::bool_algebra::poly_deg;

static CALL_COUNTER: AtomicUsize = AtomicUsize::new(0);

#[derive(Clone, Debug)]
pub struct MsolveResult {
    pub d_f4: usize,
    pub step_degrees: Vec<usize>,
    pub ok: bool,
}

fn format_bool_system(nvars: usize, eqs: &[Vec<u16>]) -> String {
    let mut out = String::new();
    for i in 0..nvars {
        if i > 0 {
            out.push_str(", ");
        }
        out.push_str(&format!("x{i}"));
    }
    out.push_str("\nboolean\n");
    let non_empty: Vec<&Vec<u16>> = eqs.iter().filter(|e| !e.is_empty()).collect();
    for (ei, eq) in non_empty.iter().enumerate() {
        if ei > 0 {
            out.push_str(",\n");
        }
        for (ti, &mask) in eq.iter().enumerate() {
            if ti > 0 {
                out.push('+');
            }
            if mask == 0 {
                out.push('1');
            } else {
                let mut first = true;
                for v in 0..nvars {
                    if ((mask >> v) & 1) != 0 {
                        if !first {
                            out.push('*');
                        }
                        out.push_str(&format!("x{v}"));
                        first = false;
                    }
                }
            }
        }
    }
    out.push('\n');
    out
}

/// Run `msolve 0.11.0` (`-g 2 -v 2`) on the identical Boolean system and extract exact `d_F4`.
pub fn run_msolve_boolean(nvars: usize, eqs: &[Vec<u16>]) -> MsolveResult {
    let pid = std::process::id();
    let seq = CALL_COUNTER.fetch_add(1, Ordering::Relaxed);
    let base = PathBuf::from(format!("/tmp/bin_ffd_msolve_{pid}_{seq}"));
    let in_path = base.with_extension("ms");
    let out_path = base.with_extension("out");

    let content = format_bool_system(nvars, eqs);
    if fs::write(&in_path, content).is_err() {
        return MsolveResult {
            d_f4: 0,
            step_degrees: Vec::new(),
            ok: false,
        };
    }

    let msolve_bin = if PathBuf::from("/home/adamburan/.local/bin/msolve").exists() {
        "/home/adamburan/.local/bin/msolve"
    } else {
        "msolve"
    };

    let output = Command::new(msolve_bin)
        .args(["-g", "2", "-v", "2", "-f"])
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .output();

    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);

    let out = match output {
        Ok(o) => o,
        Err(_) => {
            return MsolveResult {
                d_f4: 0,
                step_degrees: Vec::new(),
                ok: false,
            }
        }
    };
    if !out.status.success() {
        return MsolveResult {
            d_f4: 0,
            step_degrees: Vec::new(),
            ok: false,
        };
    }

    let stderr = String::from_utf8_lossy(&out.stderr);
    let mut step_degrees = Vec::new();

    for line in stderr.lines() {
        let trimmed = line.trim();
        // Parse F4 table lines: `<deg> <sel> <pairs> <rows> x <cols> ...`
        let tokens: Vec<&str> = trimmed.split_whitespace().collect();
        if tokens.len() >= 6 && tokens[4] == "x" {
            if let (Ok(deg), Ok(_sel), Ok(_pairs), Ok(_r), Ok(_c)) = (
                tokens[0].parse::<usize>(),
                tokens[1].parse::<usize>(),
                tokens[2].parse::<usize>(),
                tokens[3].parse::<usize>(),
                tokens[5].parse::<usize>(),
            ) {
                step_degrees.push(deg);
            }
        }
    }

    let max_init = eqs
        .iter()
        .map(|e| poly_deg(e).max(0) as usize)
        .max()
        .unwrap_or(0);
    let d_f4 = step_degrees.iter().copied().max().unwrap_or(max_init);
    MsolveResult {
        d_f4,
        step_degrees,
        ok: true,
    }
}
