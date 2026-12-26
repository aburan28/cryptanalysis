//! Shifted exception-free O(b) R1CS double-and-add verifier and live msolve 0.11.0 F4 runner.

use std::collections::HashMap;
use std::fs;
use std::io::Read;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::thread;
use std::time::{Duration, Instant};

use crate::arith::{mod_add, mod_inv, mod_mul, mod_neg, mod_sub};
use crate::curve::{Curve, Point};

#[derive(Clone, Debug)]
pub struct R1csVerifyReport {
    pub bits: u32,
    pub prime: u64,
    pub order: u64,
    pub scalar: u64,
    pub num_constraints: usize,
    pub num_witness_vars: usize,
    pub satisfied: usize,
    pub field_muls: usize,
    pub field_adds: usize,
    pub all_satisfied: bool,
}

/// Exact shifted exception-free 7b degree-2 R1CS verification for `[sum k_i 2^i] P = Q`.
/// Requires `curve.order > 3 * 2^(b-1)` and `scalar < 2^b`.
pub fn verify_shifted_r1cs_known_witness(curve: &Curve, bits: u32, scalar: u64) -> R1csVerifyReport {
    assert!(bits >= 2);
    let p = curve.p;
    let half_shift = 1u64 << (bits - 1);
    assert!(
        curve.order > 3 * half_shift,
        "curve order must exceed 3 * 2^(b-1) for unconditional exception-freedom"
    );
    assert!(scalar < (1u64 << bits));

    let r0_scalar = half_shift + 1;
    let r0 = curve.mul(r0_scalar, curve.gen);
    let q_pt = curve.mul(scalar, curve.gen);
    let q_shifted = curve.add(q_pt, r0);

    let (mut cur_x, mut cur_y) = match r0 {
        Point::Affine(x, y) => (x, y),
        Point::Inf => panic!("R0 cannot be infinity"),
    };
    let (target_x, target_y) = match q_shifted {
        Point::Affine(x, y) => (x, y),
        Point::Inf => panic!("Q + R0 cannot be infinity"),
    };

    let mut satisfied = 0usize;
    let mut field_muls = 0usize;
    let mut field_adds = 0usize;
    let num_constraints = 7 * (bits as usize);
    let num_witness_vars = 7 * (bits as usize);

    for j in 0..bits {
        let p_j = curve.mul(1u64 << j, curve.gen);
        let (aj, bj) = match p_j {
            Point::Affine(x, y) => (x, y),
            Point::Inf => panic!("P_j cannot be infinity"),
        };
        let kj = (scalar >> j) & 1;

        // Compute exact witness values for step j
        let dx = mod_sub(cur_x, aj, p);
        let zj = mod_inv(dx, p).expect("shifted R1CS guarantees x_j != a_j");
        let dy = mod_sub(cur_y, bj, p);
        let lam = mod_mul(dy, zj, p);
        let uj = mod_sub(mod_sub(mod_mul(lam, lam, p), cur_x, p), aj, p);
        let vj = mod_sub(mod_mul(lam, mod_sub(aj, uj, p), p), bj, p);
        let next_x = if kj == 1 { uj } else { cur_x };
        let next_y = if kj == 1 { vj } else { cur_y };

        // Check all 7 quadratic R1CS constraints: A_r(w) * B_r(w) == C_r(w)
        // 1) k_j * (k_j - 1) == 0
        let c1 = mod_mul(kj, mod_sub(kj, 1, p), p) == 0;
        // 2) z_j * (x_j - a_j) == 1
        let c2 = mod_mul(zj, mod_sub(cur_x, aj, p), p) == 1;
        // 3) lam_j * (x_j - a_j) == y_j - b_j
        let c3 = mod_mul(lam, mod_sub(cur_x, aj, p), p) == mod_sub(cur_y, bj, p);
        // 4) lam_j * lam_j == u_j + x_j + a_j
        let c4 = mod_mul(lam, lam, p) == mod_add(mod_add(uj, cur_x, p), aj, p);
        // 5) lam_j * (a_j - u_j) == v_j + b_j
        let c5 = mod_mul(lam, mod_sub(aj, uj, p), p) == mod_add(vj, bj, p);
        // 6) k_j * (u_j - x_j) == x_{j+1} - x_j
        let c6 = mod_mul(kj, mod_sub(uj, cur_x, p), p) == mod_sub(next_x, cur_x, p);
        // 7) k_j * (v_j - y_j) == y_{j+1} - y_j
        let c7 = mod_mul(kj, mod_sub(vj, cur_y, p), p) == mod_sub(next_y, cur_y, p);

        field_muls += 7;
        field_adds += 12;
        for ok in [c1, c2, c3, c4, c5, c6, c7] {
            if ok {
                satisfied += 1;
            }
        }
        cur_x = next_x;
        cur_y = next_y;
    }

    let boundary_ok = cur_x == target_x && cur_y == target_y;
    let all_satisfied = boundary_ok && satisfied == num_constraints;

    R1csVerifyReport {
        bits,
        prime: p,
        order: curve.order,
        scalar,
        num_constraints,
        num_witness_vars,
        satisfied,
        field_muls,
        field_adds,
        all_satisfied,
    }
}

#[derive(Clone, Debug)]
pub struct MsolveRunResult {
    pub solved: bool,
    pub timed_out: bool,
    pub wall_ms: f64,
    pub cpu_ms: f64,
    pub la_ms: f64,
    pub max_f4_deg: u32,
    pub max_mat_rows: u64,
    pub max_mat_cols: u64,
    pub rows_reduced: u64,
    pub basis_size: u64,
    pub var_values: HashMap<String, u64>,
}

/// Format an expanded polynomial over F_p from a map of `(term_str -> coeff)` where `""` is constant.
fn format_expanded_poly(terms: &[(String, u64)], p: u64) -> String {
    let mut parts = Vec::new();
    for (var_part, raw_c) in terms {
        let c = raw_c % p;
        if c == 0 {
            continue;
        }
        if var_part.is_empty() {
            parts.push(format!("{c}"));
        } else if c == 1 {
            parts.push(var_part.clone());
        } else {
            parts.push(format!("{c}*{var_part}"));
        }
    }
    if parts.is_empty() {
        "0".to_string()
    } else {
        parts.join(" + ")
    }
}

/// Build the minimal expanded degree-2 R1CS polynomial system for unknown scalar bits `k0..k{b-1}`.
/// Public boundary points `A_0 = R_0`, `A_0 + P_0`, and `A_b = Q + R_0` are substituted.
/// Variables: `6b - 5`; Equations: `6b - 3` (all strictly degree <= 2).
pub fn build_r1cs_msolve_input(
    curve: &Curve,
    bits: u32,
    target_q: Point,
) -> (String, usize, usize) {
    assert!(bits >= 2);
    let p = curve.p;
    let half_shift = 1u64 << (bits - 1);
    assert!(curve.order > 3 * half_shift);

    let r0 = curve.mul(half_shift + 1, curve.gen);
    let p0 = curve.gen;
    let r0_plus_p0 = curve.add(r0, p0);
    let q_shifted = curve.add(target_q, r0);

    let (x0, y0) = match r0 {
        Point::Affine(x, y) => (x, y),
        Point::Inf => panic!("R0 is inf"),
    };
    let (u0, v0) = match r0_plus_p0 {
        Point::Affine(x, y) => (x, y),
        Point::Inf => panic!("R0+P0 is inf"),
    };
    let (xb, yb) = match q_shifted {
        Point::Affine(x, y) => (x, y),
        Point::Inf => panic!("Q+R0 is inf"),
    };

    let mut vars = Vec::new();
    for j in 0..bits {
        vars.push(format!("k{j}"));
    }
    for j in 1..bits {
        vars.push(format!("x{j}"));
        vars.push(format!("y{j}"));
        vars.push(format!("l{j}"));
        vars.push(format!("u{j}"));
        vars.push(format!("v{j}"));
    }

    let mut eqs = Vec::new();
    // Step 0: k0^2 - k0 = 0; x1 - (u0 - x0)*k0 - x0 = 0; y1 - (v0 - y0)*k0 - y0 = 0
    eqs.push(format_expanded_poly(
        &[("k0^2".into(), 1), ("k0".into(), mod_neg(1, p))],
        p,
    ));
    let dx0 = mod_sub(u0, x0, p);
    let dy0 = mod_sub(v0, y0, p);
    eqs.push(format_expanded_poly(
        &[
            ("x1".into(), 1),
            ("k0".into(), mod_neg(dx0, p)),
            (String::new(), mod_neg(x0, p)),
        ],
        p,
    ));
    eqs.push(format_expanded_poly(
        &[
            ("y1".into(), 1),
            ("k0".into(), mod_neg(dy0, p)),
            (String::new(), mod_neg(y0, p)),
        ],
        p,
    ));

    for j in 1..bits {
        let pj = curve.mul(1u64 << j, curve.gen);
        let (aj, bj) = match pj {
            Point::Affine(x, y) => (x, y),
            Point::Inf => panic!("Pj is inf"),
        };
        let kj = format!("k{j}");
        let xj = format!("x{j}");
        let yj = format!("y{j}");
        let lj = format!("l{j}");
        let uj = format!("u{j}");
        let vj = format!("v{j}");

        // 1) kj^2 - kj = 0
        eqs.push(format_expanded_poly(
            &[(format!("{kj}^2"), 1), (kj.clone(), mod_neg(1, p))],
            p,
        ));
        // 2) lj*xj - aj*lj - yj + bj = 0
        eqs.push(format_expanded_poly(
            &[
                (format!("{lj}*{xj}"), 1),
                (lj.clone(), mod_neg(aj, p)),
                (yj.clone(), mod_neg(1, p)),
                (String::new(), bj),
            ],
            p,
        ));
        // 3) lj^2 - uj - xj - aj = 0
        eqs.push(format_expanded_poly(
            &[
                (format!("{lj}^2"), 1),
                (uj.clone(), mod_neg(1, p)),
                (xj.clone(), mod_neg(1, p)),
                (String::new(), mod_neg(aj, p)),
            ],
            p,
        ));
        // 4) lj*uj - aj*lj + vj + bj = 0
        eqs.push(format_expanded_poly(
            &[
                (format!("{lj}*{uj}"), 1),
                (lj.clone(), mod_neg(aj, p)),
                (vj.clone(), 1),
                (String::new(), bj),
            ],
            p,
        ));
        // 5) kj*uj - kj*xj + xj - x_{j+1} = 0
        if j + 1 < bits {
            let xn = format!("x{}", j + 1);
            let yn = format!("y{}", j + 1);
            eqs.push(format_expanded_poly(
                &[
                    (format!("{kj}*{uj}"), 1),
                    (format!("{kj}*{xj}"), mod_neg(1, p)),
                    (xj.clone(), 1),
                    (xn, mod_neg(1, p)),
                ],
                p,
            ));
            eqs.push(format_expanded_poly(
                &[
                    (format!("{kj}*{vj}"), 1),
                    (format!("{kj}*{yj}"), mod_neg(1, p)),
                    (yj.clone(), 1),
                    (yn, mod_neg(1, p)),
                ],
                p,
            ));
        } else {
            eqs.push(format_expanded_poly(
                &[
                    (format!("{kj}*{uj}"), 1),
                    (format!("{kj}*{xj}"), mod_neg(1, p)),
                    (xj.clone(), 1),
                    (String::new(), mod_neg(xb, p)),
                ],
                p,
            ));
            eqs.push(format_expanded_poly(
                &[
                    (format!("{kj}*{vj}"), 1),
                    (format!("{kj}*{yj}"), mod_neg(1, p)),
                    (yj.clone(), 1),
                    (String::new(), mod_neg(yb, p)),
                ],
                p,
            ));
        }
    }

    let nvars = vars.len();
    let neqs = eqs.len();
    let mut text = String::new();
    text.push_str(&vars.join(", "));
    text.push('\n');
    text.push_str(&format!("{p}\n"));
    text.push_str(&eqs.join(",\n"));
    text.push('\n');
    (text, nvars, neqs)
}

/// Build the expanded degree-2 quadratic R1CS system for `r`-round MiMC with 2 known (x, y) pairs.
pub fn build_mimc_msolve_input(
    p: u64,
    round_consts: &[u64],
    pairs: &[(u64, u64); 2],
) -> (String, usize, usize) {
    let r = round_consts.len();
    assert!(r >= 2);
    let mut vars = vec!["k".to_string()];
    for m in 0..2 {
        for i in 0..r {
            vars.push(format!("t{m}_{i}"));
            if i + 1 < r {
                vars.push(format!("s{m}_{}", i + 1));
            }
        }
    }

    let mut eqs = Vec::new();
    for (m, &(x_in, y_out)) in pairs.iter().enumerate() {
        for (i, &ci) in round_consts.iter().enumerate() {
            let t_var = format!("t{m}_{i}");
            if i == 0 {
                // w = k + (x_in + ci)
                let a = mod_add(x_in, ci, p);
                let two_a = mod_mul(2, a, p);
                let a2 = mod_mul(a, a, p);
                // t - (k^2 + 2a*k + a^2) = 0
                eqs.push(format_expanded_poly(
                    &[
                        (t_var.clone(), 1),
                        ("k^2".into(), mod_neg(1, p)),
                        ("k".into(), mod_neg(two_a, p)),
                        (String::new(), mod_neg(a2, p)),
                    ],
                    p,
                ));
                // s_{m,1} - t*k - a*t = 0
                let s_next = format!("s{m}_1");
                eqs.push(format_expanded_poly(
                    &[
                        (s_next, 1),
                        (format!("{t_var}*k"), mod_neg(1, p)),
                        (t_var, mod_neg(a, p)),
                    ],
                    p,
                ));
            } else {
                let s_cur = format!("s{m}_{i}");
                let two_c = mod_mul(2, ci, p);
                let c2 = mod_mul(ci, ci, p);
                // w = s_cur + k + ci
                // w^2 = s_cur^2 + k^2 + 2*s_cur*k + 2*ci*s_cur + 2*ci*k + ci^2
                eqs.push(format_expanded_poly(
                    &[
                        (t_var.clone(), 1),
                        (format!("{s_cur}^2"), mod_neg(1, p)),
                        ("k^2".into(), mod_neg(1, p)),
                        (format!("{s_cur}*k"), mod_neg(2, p)),
                        (s_cur.clone(), mod_neg(two_c, p)),
                        ("k".into(), mod_neg(two_c, p)),
                        (String::new(), mod_neg(c2, p)),
                    ],
                    p,
                ));
                // next - t*(s_cur + k + ci) = 0
                if i + 1 < r {
                    let s_next = format!("s{m}_{}", i + 1);
                    eqs.push(format_expanded_poly(
                        &[
                            (s_next, 1),
                            (format!("{t_var}*{s_cur}"), mod_neg(1, p)),
                            (format!("{t_var}*k"), mod_neg(1, p)),
                            (t_var, mod_neg(ci, p)),
                        ],
                        p,
                    ));
                } else {
                    // final output: y_out = s_r + k => s_r = y_out - k
                    // (y_out - k) - t*(s_cur + k + ci) = 0
                    eqs.push(format_expanded_poly(
                        &[
                            (String::new(), y_out),
                            ("k".into(), mod_neg(1, p)),
                            (format!("{t_var}*{s_cur}"), mod_neg(1, p)),
                            (format!("{t_var}*k"), mod_neg(1, p)),
                            (t_var, mod_neg(ci, p)),
                        ],
                        p,
                    ));
                }
            }
        }
    }

    let nvars = vars.len();
    let neqs = eqs.len();
    let mut text = String::new();
    text.push_str(&vars.join(", "));
    text.push('\n');
    text.push_str(&format!("{p}\n"));
    text.push_str(&eqs.join(",\n"));
    text.push('\n');
    (text, nvars, neqs)
}

fn parse_msolve_linear_gb(stdout: &str, p: u64) -> HashMap<String, u64> {
    let mut map = HashMap::new();
    for raw_line in stdout.lines() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cleaned = line
            .trim_start_matches('[')
            .trim_end_matches("]:")
            .trim_end_matches(',')
            .trim();
        if cleaned.is_empty() {
            continue;
        }
        // Expected linear element: "1*var^1+const" or "1*var^1"
        if let Some(rest) = cleaned.strip_prefix("1*") {
            if let Some((var_part, tail)) = rest.split_once("^1") {
                if tail.is_empty() {
                    map.insert(var_part.to_string(), 0);
                } else if let Some(c_str) = tail.strip_prefix('+') {
                    if let Ok(c) = c_str.parse::<u64>() {
                        map.insert(var_part.to_string(), mod_neg(c, p));
                    }
                } else if let Some(c_str) = tail.strip_prefix('-') {
                    if let Ok(c) = c_str.parse::<u64>() {
                        map.insert(var_part.to_string(), c % p);
                    }
                }
            }
        }
    }
    map
}

fn parse_msolve_stderr(stderr: &str) -> (u32, u64, u64, u64, u64, f64, f64) {
    let mut max_deg = 0u32;
    let mut max_rows = 0u64;
    let mut max_cols = 0u64;
    let mut rows_reduced = 0u64;
    let mut basis_size = 0u64;
    let mut cpu_ms = 0.0f64;
    let mut la_ms = 0.0f64;

    for line in stderr.lines() {
        let trimmed = line.trim();
        if trimmed.starts_with("overall(cpu)") {
            let toks: Vec<&str> = trimmed.split_whitespace().collect();
            if toks.len() >= 2 {
                if let Ok(sec) = toks[1].parse::<f64>() {
                    cpu_ms = sec * 1000.0;
                }
            }
            continue;
        }
        if trimmed.starts_with("linear algebra") && !trimmed.contains("option") {
            let toks: Vec<&str> = trimmed.split_whitespace().collect();
            if toks.len() >= 3 {
                if let Ok(sec) = toks[2].parse::<f64>() {
                    la_ms = sec * 1000.0;
                }
            }
            continue;
        }
        if trimmed.starts_with("size of basis") {
            if let Some(tok) = trimmed.split_whitespace().last() {
                if let Ok(v) = tok.parse::<u64>() {
                    basis_size = v;
                }
            }
            continue;
        }
        if trimmed.starts_with("#rows reduced") {
            if let Some(tok) = trimmed.split_whitespace().last() {
                if let Ok(v) = tok.parse::<u64>() {
                    rows_reduced = v;
                }
            }
            continue;
        }
        if trimmed.starts_with("max. matrix data") {
            let toks: Vec<&str> = trimmed.split_whitespace().collect();
            for i in 0..toks.len() {
                if toks[i] == "x" && i >= 1 && i + 1 < toks.len() {
                    if let (Ok(r), Ok(c)) = (toks[i - 1].parse::<u64>(), toks[i + 1].parse::<u64>())
                    {
                        if r * c >= max_rows * max_cols {
                            max_rows = r;
                            max_cols = c;
                        }
                    }
                }
            }
            continue;
        }
        // F4 round row: "  deg  sel  pairs  rows x cols  density% ..."
        let toks: Vec<&str> = trimmed.split_whitespace().collect();
        if toks.len() >= 6 && toks[4] == "x" {
            if let (Ok(deg), Ok(r), Ok(c)) = (
                toks[0].parse::<u32>(),
                toks[3].parse::<u64>(),
                toks[5].parse::<u64>(),
            ) {
                if deg > max_deg {
                    max_deg = deg;
                }
                if r * c >= max_rows * max_cols {
                    max_rows = r;
                    max_cols = c;
                }
            }
        }
    }
    (
        max_deg,
        max_rows,
        max_cols,
        rows_reduced,
        basis_size,
        cpu_ms,
        la_ms,
    )
}

pub fn run_msolve_system(
    input_text: &str,
    p: u64,
    hash_bits: u32,
    timeout_ms: u64,
    tag: &str,
) -> MsolveRunResult {
    let pid = std::process::id();
    let tmp_path: PathBuf = std::env::temp_dir().join(format!("pard_msolve_{pid}_{tag}.ms"));
    fs::write(&tmp_path, input_text).expect("write temp msolve input");

    let start = Instant::now();
    let mut child = Command::new("msolve")
        .arg("-f")
        .arg(&tmp_path)
        .arg("-t")
        .arg("1")
        .arg("-s")
        .arg(hash_bits.to_string())
        .arg("-g")
        .arg("2")
        .arg("-v")
        .arg("2")
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("failed to spawn msolve binary");

    let mut out_pipe = child.stdout.take().expect("stdout pipe");
    let mut err_pipe = child.stderr.take().expect("stderr pipe");

    let out_handle = thread::spawn(move || {
        let mut s = String::new();
        let _ = out_pipe.read_to_string(&mut s);
        s
    });
    let err_handle = thread::spawn(move || {
        let mut s = String::new();
        let _ = err_pipe.read_to_string(&mut s);
        s
    });

    let timeout = Duration::from_millis(timeout_ms);
    let mut timed_out = false;
    let status = loop {
        if let Some(st) = child.try_wait().expect("try_wait msolve") {
            break Some(st);
        }
        if start.elapsed() >= timeout {
            timed_out = true;
            let _ = child.kill();
            let _ = child.wait();
            break None;
        }
        thread::sleep(Duration::from_millis(2));
    };

    let wall_ms = start.elapsed().as_secs_f64() * 1000.0;
    let stdout = out_handle.join().unwrap_or_default();
    let stderr = err_handle.join().unwrap_or_default();
    let _ = fs::remove_file(&tmp_path);

    let (max_f4_deg, max_mat_rows, max_mat_cols, rows_reduced, basis_size, cpu_ms, la_ms) =
        parse_msolve_stderr(&stderr);

    if timed_out {
        return MsolveRunResult {
            solved: false,
            timed_out: true,
            wall_ms,
            cpu_ms,
            la_ms,
            max_f4_deg,
            max_mat_rows,
            max_mat_cols,
            rows_reduced,
            basis_size,
            var_values: HashMap::new(),
        };
    }

    let ok_exit = status.map(|s| s.success()).unwrap_or(false);
    let var_values = if ok_exit {
        parse_msolve_linear_gb(&stdout, p)
    } else {
        HashMap::new()
    };

    MsolveRunResult {
        solved: ok_exit && !var_values.is_empty(),
        timed_out: false,
        wall_ms,
        cpu_ms,
        la_ms,
        max_f4_deg,
        max_mat_rows,
        max_mat_cols,
        rows_reduced,
        basis_size,
        var_values,
    }
}
