//! Live `msolve 0.11.0` cross-verification harness (`boolean` ring, `-g 2 -v 2`).
//! Used exclusively in Panel 1 to verify 100% parity between our zero-dependency
//! Rust degree-4 Boolean F4 refutation oracle and `msolve 0.11.0` on matched
//! `(m = 3, l in {4, 5, 6})` UNSAT and planted-SAT draws.

use crate::gf2m::BoolPoly;
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

static TMP_SEQ: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Debug)]
pub struct MsolveVerdict {
    /// True iff msolve computed reduced Groebner basis `{1}` (UNSAT).
    pub unsat: bool,
    /// Maximum F4 round degree reported by `msolve -v 2` (0 if solved during preprocessing).
    pub max_deg: u32,
    /// True iff `unsat && max_deg <= 4`.
    pub refutes_at_deg4: bool,
}

/// Run live `msolve` (`boolean` ring, `-g 2 -v 2`) on `system` with `n_vars` variables
/// and optional `fixes`.
pub fn run_msolve_boolean(
    system: &[BoolPoly],
    n_vars: usize,
    fixes: &[(usize, bool)],
    threads: usize,
) -> Result<MsolveVerdict, String> {
    let mut fixed = vec![false; n_vars];
    for &(v, _) in fixes {
        if v < n_vars {
            fixed[v] = true;
        }
    }
    let rem_vars: Vec<usize> = (0..n_vars).filter(|&i| !fixed[i]).collect();

    let mut input = String::with_capacity(64 * 1024);
    for (idx, &v) in rem_vars.iter().enumerate() {
        if idx > 0 {
            input.push_str(", ");
        }
        input.push('x');
        input.push_str(&v.to_string());
    }
    input.push_str("\nboolean\n");

    let mut poly_lines: Vec<String> = Vec::with_capacity(system.len());
    for raw_p in system {
        let p = if fixes.is_empty() {
            raw_p.clone()
        } else {
            raw_p.specialise(fixes)
        };
        if p.is_zero() {
            continue;
        }
        if p.is_one() {
            return Ok(MsolveVerdict {
                unsat: true,
                max_deg: 0,
                refutes_at_deg4: true,
            });
        }
        let mut s = String::new();
        for (ti, &m) in p.terms.iter().enumerate() {
            if ti > 0 {
                s.push_str(" + ");
            }
            if m == 0 {
                s.push('1');
            } else {
                let mut first = true;
                let mut bits = m;
                while bits != 0 {
                    let v = bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    if !first {
                        s.push('*');
                    }
                    first = false;
                    s.push('x');
                    s.push_str(&v.to_string());
                }
            }
        }
        poly_lines.push(s);
    }
    input.push_str(&poly_lines.join(",\n"));
    input.push('\n');

    let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let in_path: PathBuf = std::env::temp_dir().join(format!("bin_hge8_{pid}_{seq}.ms"));
    let out_path: PathBuf = std::env::temp_dir().join(format!("bin_hge8_{pid}_{seq}.out"));

    fs::write(&in_path, input).map_err(|e| format!("write msolve input: {e}"))?;

    let output = Command::new("msolve")
        .arg("-t")
        .arg(threads.max(1).to_string())
        .arg("-g")
        .arg("2")
        .arg("-v")
        .arg("2")
        .arg("-f")
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .output()
        .map_err(|e| format!("exec msolve: {e}"))?;

    let out_text = fs::read_to_string(&out_path).unwrap_or_default();
    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);

    if !output.status.success() {
        return Err(format!("msolve exited with status {}", output.status));
    }

    let stderr_str = String::from_utf8_lossy(&output.stderr);
    let mut max_deg = 0u32;
    for line in stderr_str.lines() {
        let s = line.trim();
        if s.contains(" x ") {
            if let Some(tok) = s.split_whitespace().next() {
                if let Ok(d) = tok.parse::<u32>() {
                    if d > max_deg {
                        max_deg = d;
                    }
                }
            }
        }
    }

    // Check if reduced GB is `[1]` (msolve `-g 2` prints `#...` header then `[1]:` or `1:` / `No solution`).
    let unsat = stderr_str.contains("No solution")
        || stderr_str.contains("Grobner basis has a single element")
        || out_text.lines().any(|l| {
            let t = l.trim();
            t == "1" || t == "1:" || t == "[1]:" || t == "[-1]:"
        });

    Ok(MsolveVerdict {
        unsat,
        max_deg,
        refutes_at_deg4: unsat && max_deg <= 4,
    })
}
