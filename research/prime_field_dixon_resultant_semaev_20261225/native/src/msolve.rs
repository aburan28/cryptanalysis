#![forbid(unsafe_code)]

//! Clean wrapper and exact reduced lex Groebner basis parser for `msolve 0.11.0`.

use crate::fp::{FpCtx, Poly, SplitMix64};
use std::collections::BTreeSet;
use std::fs;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Debug)]
pub struct MsolveRun {
    pub solutions: Vec<Vec<u64>>,
    pub max_mat_rows: usize,
    pub max_mat_cols: usize,
    pub peak_cells: usize,
    pub f4_rounds: usize,
    pub wall_ms: f64,
    pub msolve_cpu_s: f64,
}

/// Sparse multivariate polynomial term: (coeff, exponents_per_var).
#[derive(Clone, Debug)]
struct MTerm {
    coeff: u64,
    exps: Vec<usize>,
}

fn parse_poly_expr(expr: &str, vars: &[&str], p: u64) -> Vec<MTerm> {
    let clean: String = expr.chars().filter(|c| !c.is_whitespace()).collect();
    if clean.is_empty() || clean == "0" {
        return Vec::new();
    }
    let mut terms = Vec::new();
    // Split on '+' or '-' while keeping sign
    let bytes = clean.as_bytes();
    let mut start = 0usize;
    let mut idx = 0usize;
    while idx <= bytes.len() {
        let is_split = idx == bytes.len()
            || (idx > start && (bytes[idx] == b'+' || bytes[idx] == b'-'));
        if is_split {
            let chunk = &clean[start..idx];
            if !chunk.is_empty() {
                let (neg, body) = if let Some(rest) = chunk.strip_prefix('-') {
                    (true, rest)
                } else if let Some(rest) = chunk.strip_prefix('+') {
                    (false, rest)
                } else {
                    (false, chunk)
                };
                let mut coeff = 1u64;
                let mut exps = vec![0usize; vars.len()];
                for factor in body.split('*') {
                    if factor.is_empty() {
                        continue;
                    }
                    if let Ok(num) = factor.parse::<u64>() {
                        coeff = (((coeff as u128) * (num as u128)) % (p as u128)) as u64;
                    } else {
                        let (vname, exp) = if let Some((vn, es)) = factor.split_once('^') {
                            (vn, es.parse::<usize>().expect("valid exponent"))
                        } else {
                            (factor, 1usize)
                        };
                        let pos = vars
                            .iter()
                            .position(|&v| v == vname)
                            .unwrap_or_else(|| panic!("unknown msolve var '{}'", vname));
                        exps[pos] += exp;
                    }
                }
                if neg && coeff != 0 {
                    coeff = p - coeff;
                }
                if coeff != 0 {
                    terms.push(MTerm { coeff, exps });
                }
            }
            start = idx;
        }
        idx += 1;
    }
    terms
}

/// Evaluate a parsed basis polynomial into a univariate Poly in `target_var`, assuming
/// all variables with index > target_var are assigned in `assigned` and returning None
/// if the polynomial involves any variable with index < target_var.
fn specialize_to_var(
    terms: &[MTerm],
    target_var: usize,
    assigned: &[Option<u64>],
    ctx: &mut FpCtx,
) -> Option<Poly> {
    let mut max_deg = 0usize;
    for t in terms {
        for (vi, &e) in t.exps.iter().enumerate() {
            if vi < target_var && e > 0 {
                return None;
            }
        }
        max_deg = max_deg.max(t.exps[target_var]);
    }
    let mut coeffs = vec![0u64; max_deg + 1];
    for t in terms {
        let mut c = t.coeff;
        for (vi, &e) in t.exps.iter().enumerate().skip(target_var + 1) {
            if e > 0 {
                let val = assigned[vi].expect("higher-index variable must be assigned");
                let pv = ctx.pow(val, e as u64);
                c = ctx.mul(c, pv);
            }
        }
        let d = t.exps[target_var];
        coeffs[d] = ctx.add(coeffs[d], c);
    }
    Some(Poly::from_coeffs(coeffs, ctx.p))
}

fn eval_mterm_poly(terms: &[MTerm], vals: &[u64], ctx: &mut FpCtx) -> u64 {
    let mut acc = 0u64;
    for t in terms {
        let mut c = t.coeff;
        for (vi, &e) in t.exps.iter().enumerate() {
            if e > 0 {
                let pv = ctx.pow(vals[vi], e as u64);
                c = ctx.mul(c, pv);
            }
        }
        acc = ctx.add(acc, c);
    }
    acc
}

fn solve_lex_basis_recursive(
    basis: &[Vec<MTerm>],
    var_idx: isize,
    assigned: &mut [Option<u64>],
    ctx: &mut FpCtx,
    rng: &mut SplitMix64,
    out: &mut BTreeSet<Vec<u64>>,
) {
    if var_idx < 0 {
        let vals: Vec<u64> = assigned.iter().map(|v| v.unwrap()).collect();
        if basis.iter().all(|poly| eval_mterm_poly(poly, &vals, ctx) == 0) {
            out.insert(vals);
        }
        return;
    }
    let vi = var_idx as usize;
    let mut g = Poly::zero();
    for poly in basis {
        if let Some(uni) = specialize_to_var(poly, vi, assigned, ctx) {
            if !uni.is_zero() {
                g = if g.is_zero() {
                    uni.monic(ctx)
                } else {
                    g.gcd(&uni, ctx)
                };
            }
        }
    }
    if g.is_zero() {
        return;
    }
    let roots = g.find_all_fp_roots(ctx, rng);
    for r in roots {
        assigned[vi] = Some(r);
        solve_lex_basis_recursive(basis, var_idx - 1, assigned, ctx, rng, out);
    }
    assigned[vi] = None;
}

/// Format univariate Poly in variable `var` for msolve.
pub fn format_univariate_msolve(poly: &Poly, var: &str) -> String {
    let mut terms = Vec::new();
    for (deg, &c) in poly.coeffs.iter().enumerate().rev() {
        if c == 0 {
            continue;
        }
        if deg == 0 {
            terms.push(c.to_string());
        } else if deg == 1 {
            terms.push(format!("{}*{}", c, var));
        } else {
            terms.push(format!("{}*{}^{}", c, var, deg));
        }
    }
    if terms.is_empty() {
        "0".to_string()
    } else {
        terms.join(" + ")
    }
}

/// Invoke `msolve 0.11.0` (`-v 2 -x 2 -t 1`) on the given system and extract all F_p solutions
/// plus F4 matrix telemetry.
pub fn run_msolve(
    vars: &[&str],
    p: u64,
    polys: &[String],
    rng: &mut SplitMix64,
) -> MsolveRun {
    let seq = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let tmp_path = std::env::temp_dir().join(format!("pdrs_msolve_{}_{}.ms", pid, seq));

    let mut content = String::new();
    content.push_str(&vars.join(", "));
    content.push('\n');
    content.push_str(&p.to_string());
    content.push('\n');
    for (i, poly) in polys.iter().enumerate() {
        content.push_str(poly);
        if i + 1 < polys.len() {
            content.push(',');
        }
        content.push('\n');
    }
    fs::write(&tmp_path, &content).expect("write temp msolve file");

    let t0 = Instant::now();
    let output = Command::new("msolve")
        .arg("-f")
        .arg(&tmp_path)
        .arg("-v")
        .arg("2")
        .arg("-x")
        .arg("2")
        .arg("-t")
        .arg("1")
        .output()
        .expect("failed to execute msolve");
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let _ = fs::remove_file(&tmp_path);

    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "msolve failed (rc={:?}): stderr={}",
        output.status.code(),
        stderr
    );

    // Parse F4 matrix telemetry from stderr
    let mut max_rows = 0usize;
    let mut max_cols = 0usize;
    let mut peak_cells = 0usize;
    let mut f4_rounds = 0usize;
    let mut msolve_cpu_s = 0.0f64;

    for line in stderr.lines() {
        let trim = line.trim();
        if let Some(rest) = trim.strip_prefix("max. matrix data") {
            let parts: Vec<&str> = rest.split_whitespace().collect();
            if parts.len() >= 3 && parts[1] == "x" {
                if let (Ok(r), Ok(c)) = (parts[0].parse::<usize>(), parts[2].parse::<usize>()) {
                    max_rows = r;
                    max_cols = c;
                    peak_cells = peak_cells.max(r * c);
                }
            }
        } else if trim.contains(" new ") && trim.contains(" zero ") && trim.contains(" x ") {
            // Check if this is a round line starting with a degree integer
            let toks: Vec<&str> = trim.split_whitespace().collect();
            if toks.len() >= 6 && toks[0].parse::<usize>().is_ok() && toks[4] == "x" {
                f4_rounds += 1;
                if let (Ok(r), Ok(c)) = (toks[3].parse::<usize>(), toks[5].parse::<usize>()) {
                    if r * c > peak_cells {
                        peak_cells = r * c;
                        max_rows = r;
                        max_cols = c;
                    }
                }
            }
        } else if trim.starts_with("msolve overall time") {
            if let Some(pos) = trim.find('/') {
                let after = trim[pos + 1..].trim();
                if let Some(num_str) = after.split_whitespace().next() {
                    if let Ok(v) = num_str.parse::<f64>() {
                        msolve_cpu_s = v;
                    }
                }
            }
        }
    }

    // Parse reduced lex Groebner basis from stdout: `[p1, p2, ...]:`
    let non_comment: String = stdout
        .lines()
        .filter(|l| !l.trim_start().starts_with('#'))
        .collect::<Vec<_>>()
        .join("");
    let trimmed = non_comment.trim();
    let inner = trimmed
        .strip_prefix('[')
        .and_then(|s| s.strip_suffix("]:").or_else(|| s.strip_suffix(']')))
        .unwrap_or_else(|| panic!("unexpected msolve output: {}", stdout));

    let mut solutions = Vec::new();
    let inner_trim = inner.trim();
    if inner_trim != "1" && inner_trim != "-1" && !inner_trim.is_empty() {
        let basis: Vec<Vec<MTerm>> = inner_trim
            .split(',')
            .map(|e| parse_poly_expr(e, vars, p))
            .filter(|t| !t.is_empty())
            .collect();
        let mut ctx = FpCtx::new(p);
        let mut assigned = vec![None; vars.len()];
        let mut sol_set = BTreeSet::new();
        solve_lex_basis_recursive(
            &basis,
            (vars.len() as isize) - 1,
            &mut assigned,
            &mut ctx,
            rng,
            &mut sol_set,
        );
        solutions = sol_set.into_iter().collect();
    }

    MsolveRun {
        solutions,
        max_mat_rows: max_rows,
        max_mat_cols: max_cols,
        peak_cells,
        f4_rounds,
        wall_ms,
        msolve_cpu_s,
    }
}
