#![forbid(unsafe_code)]

use crate::fp::{mod_neg, MultiPoly};
use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

static TMP_SEQ: AtomicU64 = AtomicU64::new(0);

struct TempDirGuard {
    dir: PathBuf,
}

impl TempDirGuard {
    fn create() -> Self {
        let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
        let pid = std::process::id();
        let dir = std::env::temp_dir().join(format!("theta-riemann-msolve-{pid}-{seq}"));
        fs::create_dir_all(&dir).expect("create temp msolve dir");
        Self { dir }
    }
}

impl Drop for TempDirGuard {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

#[derive(Clone, Debug)]
pub struct MsolveRun {
    pub unsat: bool,
    pub max_f4_degree: u32,
    pub peak_rows: u64,
    pub peak_cols: u64,
    pub peak_f4_cells: u64,
    pub total_f4_rows: u64,
    pub f4_rounds: u64,
    pub basis_size: usize,
    pub wall_ms: f64,
    pub basis: Vec<MultiPoly>,
}

fn parse_msolve_telemetry(log: &str) -> (u32, u64, u64, u64, u64, u64) {
    let mut max_deg = 0u32;
    let mut peak_rows = 0u64;
    let mut peak_cols = 0u64;
    let mut peak_cells = 0u64;
    let mut total_rows = 0u64;
    let mut f4_rounds = 0u64;

    for line in log.lines() {
        let t = line.trim();
        let tokens: Vec<&str> = t.split_whitespace().collect();
        if tokens.len() >= 7 && tokens[4] == "x" {
            if let (Ok(deg), Ok(rows), Ok(cols)) = (
                tokens[0].parse::<u32>(),
                tokens[3].parse::<u64>(),
                tokens[5].parse::<u64>(),
            ) {
                f4_rounds += 1;
                max_deg = max_deg.max(deg);
                total_rows = total_rows.saturating_add(rows);
                let cells = rows.saturating_mul(cols);
                if cells >= peak_cells {
                    peak_cells = cells;
                    peak_rows = rows;
                    peak_cols = cols;
                }
            }
        }
    }
    (max_deg, peak_rows, peak_cols, peak_cells, total_rows, f4_rounds)
}

/// Parse reduced DRL Gröbner basis output of `msolve -g 2` into exact `MultiPoly` values over `F_p`.
pub fn parse_msolve_gb(out_text: &str, var_names: &[&str], p: u64) -> (bool, Vec<MultiPoly>) {
    let mut var_map = HashMap::with_capacity(var_names.len());
    for (i, &name) in var_names.iter().enumerate() {
        var_map.insert(name, i);
    }

    let cleaned: String = out_text
        .lines()
        .filter(|l| !l.trim_start().starts_with('#'))
        .collect::<Vec<&str>>()
        .join("");

    let start = cleaned.find('[').expect("msolve output missing '['");
    let end = cleaned.rfind(']').expect("msolve output missing ']'");
    let body = cleaned[start + 1..end].trim();
    if body == "1" || body == "-1" {
        return (true, vec![MultiPoly::constant(var_names.len(), 1, p)]);
    }
    if body.is_empty() {
        return (false, Vec::new());
    }

    let mut basis = Vec::new();
    for raw_poly in body.split(',') {
        let s = raw_poly.trim();
        if s.is_empty() {
            continue;
        }
        let mut mp = MultiPoly::zero(var_names.len(), p);
        let bytes = s.as_bytes();
        let mut pos = 0usize;
        while pos < bytes.len() {
            while pos < bytes.len() && bytes[pos].is_ascii_whitespace() {
                pos += 1;
            }
            if pos >= bytes.len() {
                break;
            }
            let mut negative = false;
            if bytes[pos] == b'+' {
                pos += 1;
            } else if bytes[pos] == b'-' {
                negative = true;
                pos += 1;
            }
            let term_start = pos;
            while pos < bytes.len() && bytes[pos] != b'+' && bytes[pos] != b'-' {
                pos += 1;
            }
            let term_str = s[term_start..pos].trim();
            if term_str.is_empty() {
                continue;
            }
            let mut coeff = 1u64;
            let mut exp = vec![0u16; var_names.len()];
            for factor in term_str.split('*') {
                let f = factor.trim();
                if f.is_empty() {
                    continue;
                }
                if let Ok(num) = f.parse::<u64>() {
                    coeff = ((u128::from(coeff) * u128::from(num)) % u128::from(p)) as u64;
                } else if let Some((vname, pow_s)) = f.split_once('^') {
                    let vi = *var_map
                        .get(vname.trim())
                        .unwrap_or_else(|| panic!("unknown variable {vname}"));
                    let e: u16 = pow_s.trim().parse().expect("exponent u16");
                    exp[vi] += e;
                } else {
                    let vi = *var_map
                        .get(f)
                        .unwrap_or_else(|| panic!("unknown variable {f}"));
                    exp[vi] += 1;
                }
            }
            if negative {
                coeff = mod_neg(coeff, p);
            }
            mp.add_term(exp, coeff);
        }
        if mp.is_constant_one() {
            return (true, vec![mp]);
        }
        basis.push(mp);
    }
    (false, basis)
}

/// Invoke `msolve 0.11.0` with canonical deterministic single-threaded DRL F4 flags:
/// `-g 2 -v 2 -t 1 --signature-f4 0`.
pub fn run_msolve_f4(var_names: &[&str], p: u64, polys: &[MultiPoly]) -> MsolveRun {
    let guard = TempDirGuard::create();
    let inp_path = guard.dir.join("in.ms");
    let out_path = guard.dir.join("out.ms");

    let mut content = String::with_capacity(polys.len() * 128);
    content.push_str(&var_names.join(","));
    content.push('\n');
    content.push_str(&p.to_string());
    content.push('\n');
    for (idx, poly) in polys.iter().enumerate() {
        if idx > 0 {
            content.push_str(",\n");
        }
        content.push_str(&poly.format_msolve(var_names));
    }
    content.push('\n');
    fs::write(&inp_path, content).expect("write msolve input");

    let t0 = Instant::now();
    let output = Command::new("msolve")
        .args([
            "-g",
            "2",
            "-v",
            "2",
            "-t",
            "1",
            "--signature-f4",
            "0",
            "-f",
        ])
        .arg(&inp_path)
        .arg("-o")
        .arg(&out_path)
        .output()
        .expect("spawn msolve");
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "msolve exited with {:?}: stderr={}",
        output.status,
        stderr
    );
    let mut combined = String::with_capacity(stdout.len() + stderr.len() + 1);
    combined.push_str(&stdout);
    combined.push('\n');
    combined.push_str(&stderr);

    let (max_f4_degree, peak_rows, peak_cols, peak_f4_cells, total_f4_rows, f4_rounds) =
        parse_msolve_telemetry(&combined);
    let out_text = fs::read_to_string(&out_path).expect("read msolve output");
    let (unsat, basis) = parse_msolve_gb(&out_text, var_names, p);
    let basis_size = basis.len();

    MsolveRun {
        unsat,
        max_f4_degree,
        peak_rows,
        peak_cols,
        peak_f4_cells,
        total_f4_rows,
        f4_rounds,
        basis_size,
        wall_ms,
        basis,
    }
}

/// Evaluate whether a candidate assignment satisfies every polynomial in the reduced Gröbner basis.
pub fn basis_vanishes_at(run: &MsolveRun, vals: &[u64]) -> bool {
    if run.unsat {
        return false;
    }
    run.basis.iter().all(|poly| poly.eval(vals) == 0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn msolve_sat_and_unsat_gb_parser() {
        let p = 307u64;
        let x = MultiPoly::var(2, 0, p);
        let y = MultiPoly::var(2, 1, p);
        let c1 = MultiPoly::constant(2, 1, p);
        let c2 = MultiPoly::constant(2, 2, p);
        let c3 = MultiPoly::constant(2, 3, p);

        let sat_polys = vec![x.sq().sub(&c1), y.sub(&x.scale(2)).sub(&c3)];
        let run = run_msolve_f4(&["x", "y"], p, &sat_polys);
        assert!(!run.unsat);
        assert!(basis_vanishes_at(&run, &[1, 5]));
        assert!(basis_vanishes_at(&run, &[306, 1]));
        assert!(!basis_vanishes_at(&run, &[2, 7]));

        let unsat_polys = vec![x.sq().sub(&c1), x.sq().sub(&c2)];
        let run_u = run_msolve_f4(&["x", "y"], p, &unsat_polys);
        assert!(run_u.unsat);
        assert!(!basis_vanishes_at(&run_u, &[1, 5]));
    }
}
