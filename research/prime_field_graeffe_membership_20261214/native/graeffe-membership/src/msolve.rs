//! Secondary Groebner stage: the **membership system in the unknown coefficients**, emitted in
//! both presentations and solved with msolve 0.9.4 (`PROTOCOL.md` section 4, "Secondary msolve
//! stage"). This stage is secondary: the degree-growth question is answered by the exact
//! symbolic expansion, not by msolve. A timeout is a censored cell that is kept.

use crate::field::Fp;
use crate::json::J;
use crate::symbolic::{self, MPoly};
use crate::tower::{self, Kind};
use std::io::Write;
use std::process::{Command, Stdio};

pub const MSOLVE_BIN: &str = "/usr/bin/msolve";
pub const TIMEOUT_S: u64 = 60;

/// `(x - c)^m` coefficients over `F_p`.
fn target_coeffs(p: u64, c: u64, m: usize) -> Vec<u64> {
    let mut f = Fp::new(p);
    crate::poly::x_minus_c_pow(&mut f, c, m)
}

/// The equations of one presentation: coefficient-wise difference against the accepting target.
fn equations(p: u64, m: usize, t: u32, dickson: bool, c_top: u64, which: &str) -> Vec<MPoly> {
    match which {
        "graeffe" => {
            let (coeffs, _) = symbolic::graeffe_coeffs(p, m, t, dickson);
            let target = target_coeffs(p, c_top, m);
            (0..m)
                .map(|j| {
                    let mut e = coeffs[j].clone();
                    e.sub_assign(&MPoly::constant(p, target[j]));
                    e
                })
                .collect()
        }
        "qring" => {
            let (r, _) = symbolic::qring_coeffs(p, m, t, dickson);
            (0..m)
                .map(|j| {
                    let mut e = r[j].clone();
                    if j == 0 {
                        e.sub_assign(&MPoly::constant(p, c_top));
                    }
                    e
                })
                .collect()
        }
        other => panic!("unknown presentation {other}"),
    }
}

fn write_system(path: &std::path::Path, p: u64, m: usize, eqs: &[MPoly]) -> std::io::Result<()> {
    let vars: Vec<String> = (0..m).map(|i| format!("e{i}")).collect();
    let mut s = String::new();
    s.push_str(&vars.join(","));
    s.push('\n');
    s.push_str(&format!("{p}\n"));
    let rendered: Vec<String> = eqs.iter().map(|e| symbolic::render_msolve(e, m)).collect();
    s.push_str(&rendered.join(",\n"));
    s.push('\n');
    std::fs::write(path, s)
}

/// Pull the structural numbers out of msolve's `-v 2` trace. Round lines read
/// `deg sel pairs R x C density ...` and the summary lines `reduce final basis R x C ...` /
/// `max. matrix data R x C ...`; the dimensions are written `R x C` with spaces.
fn parse_verbose(text: &str) -> (Option<u64>, Option<u64>, Option<u64>) {
    let mut max_deg: Option<u64> = None;
    let mut max_rows: Option<u64> = None;
    let mut max_cols: Option<u64> = None;
    for line in text.lines() {
        let toks: Vec<&str> = line.split_whitespace().collect();
        for k in 0..toks.len().saturating_sub(2) {
            if toks[k + 1] != "x" {
                continue;
            }
            let (Ok(r), Ok(c)) = (
                toks[k].trim_end_matches(',').parse::<u64>(),
                toks[k + 2].trim_end_matches(',').parse::<u64>(),
            ) else {
                continue;
            };
            if r == 0 || c == 0 {
                continue;
            }
            // a round line starts with its F4 degree
            if k >= 1 {
                if let Ok(d) = toks[0].parse::<u64>() {
                    max_deg = Some(max_deg.map_or(d, |x: u64| x.max(d)));
                }
            }
            max_rows = Some(max_rows.map_or(r, |x: u64| x.max(r)));
            max_cols = Some(max_cols.map_or(c, |x: u64| x.max(c)));
            break;
        }
    }
    (max_deg, max_rows, max_cols)
}

/// Is `mono` a pure power `e{i}` or `e{i}^k` of a single variable?
fn pure_power_var(mono: &str) -> Option<usize> {
    let rest = mono.strip_prefix('e')?;
    let digits: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
    if digits.is_empty() {
        return None;
    }
    let tail = &rest[digits.len()..];
    let ok = tail.is_empty()
        || (tail.starts_with('^') && tail[1..].chars().all(|c| c.is_ascii_digit()) && tail.len() > 1);
    if ok {
        digits.parse::<usize>().ok()
    } else {
        None
    }
}

/// From the `-g 2` tail (`#length of basis: N ...` and the bracketed basis with each element's
/// leading monomial first): the basis length and whether the quotient algebra is zero-dimensional
/// (every variable has a pure-power leading monomial).
fn parse_basis(text: &str, nvars: usize) -> (Option<u64>, Option<bool>) {
    let mut basis_len = None;
    let mut pure: Vec<bool> = vec![false; nvars];
    let mut in_basis = false;
    let mut seen_any = false;
    for raw in text.lines() {
        let l = raw.trim();
        if let Some(rest) = l.strip_prefix("#length of basis:") {
            if let Some(tok) = rest.split_whitespace().next() {
                basis_len = tok.parse::<u64>().ok();
            }
            continue;
        }
        let starts = l.starts_with('[');
        if !in_basis && !starts {
            continue;
        }
        in_basis = true;
        let mut body = l.trim_start_matches('[');
        let ends = body.ends_with("]:") || body.ends_with(']');
        body = body.trim_end_matches("]:").trim_end_matches(']').trim_end_matches(',');
        if !body.is_empty() {
            seen_any = true;
            let head = body.split('+').next().unwrap_or("");
            // strip a leading coefficient `N*`
            let mono = match head.split_once('*') {
                Some((coef, m)) if coef.chars().all(|c| c.is_ascii_digit()) && !coef.is_empty() => m,
                _ => head,
            };
            if let Some(i) = pure_power_var(mono) {
                if i < nvars {
                    pure[i] = true;
                }
            }
        }
        if ends {
            break;
        }
    }
    let zero_dim = if seen_any && nvars > 0 {
        Some(pure.iter().all(|&b| b))
    } else {
        None
    };
    (basis_len, zero_dim)
}

/// The Debian package version of `/usr/bin/msolve` (msolve 0.9.4 has no `--version` flag).
fn msolve_package_version() -> Option<String> {
    let out = Command::new("dpkg-query")
        .args(["-W", "-f=${Package} ${Version}\n", "msolve"])
        .output()
        .ok()?;
    let s = String::from_utf8_lossy(&out.stdout).trim().to_string();
    if s.is_empty() {
        None
    } else {
        Some(s)
    }
}

/// Run one msolve cell under the frozen limits.
fn run_one(path: &std::path::Path) -> (String, Option<i32>, u128, bool) {
    let t0 = std::time::Instant::now();
    // ulimit caps address space at 4 GiB; timeout enforces the 60 s frozen limit. The CPU pin
    // comes from GRAEFE_PIN_CPU (the session's single allowed CPU); unset, the child inherits the
    // parent's affinity.
    let cmd = format!(
        "ulimit -v 4194304; exec timeout {TIMEOUT_S} {MSOLVE_BIN} -g 2 -v 2 -t 1 -f {}",
        path.display()
    );
    let mut command = Command::new("bash");
    if let Ok(cpu) = std::env::var("GRAEFE_PIN_CPU") {
        if !cpu.is_empty() {
            command = Command::new("taskset");
            command.args(["-c", &cpu, "bash"]);
        }
    }
    let child = command
        .args(["-lc", &cmd])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output();
    match child {
        Ok(o) => {
            let mut text = String::from_utf8_lossy(&o.stdout).to_string();
            text.push('\n');
            text.push_str(&String::from_utf8_lossy(&o.stderr));
            let code = o.status.code();
            let timed_out = code == Some(124);
            (text, code, t0.elapsed().as_millis(), timed_out)
        }
        Err(e) => (format!("spawn error: {e}"), None, t0.elapsed().as_millis(), false),
    }
}

/// The frozen cells plus clearly labelled supplementary ones.
pub fn run_cells(outdir: &std::path::Path) -> std::io::Result<J> {
    let sysdir = outdir.join("msolve-systems");
    std::fs::create_dir_all(&sysdir)?;
    let available = std::path::Path::new(MSOLVE_BIN).exists();

    // (m, t, registered-by-the-protocol?) -- the protocol's cell is the smallest registered t at
    // which the quotient-ring tower has begun reducing: m=2 -> t=1, m=3 -> t=2.
    let cells: [(usize, u32, bool); 6] = [
        (2, 1, true),
        (3, 2, true),
        (2, 2, false),
        (2, 3, false),
        (3, 3, false),
        (2, 4, false),
    ];

    let mut out = Vec::new();
    for (m, t, registered) in cells {
        for kind in [Kind::Kummer, Kind::Dickson] {
            let (p, a, b) = match kind {
                Kind::Kummer => (12289u64, 3u64, 9u64),
                Kind::Dickson => (8191u64, 3u64, 2u64),
            };
            let mut f = Fp::new(p);
            let fb = match tower::build_factor_base(&mut f, kind, t, a, b) {
                Some(fb) => fb,
                None => continue,
            };
            for which in ["graeffe", "qring"] {
                let eqs = equations(p, m, t, kind == Kind::Dickson, fb.c_top, which);
                let max_input_degree = eqs.iter().filter_map(|e| e.total_degree()).max();
                let name = format!("{which}-{}-m{m}-t{t}.ms", kind.as_str());
                let path = sysdir.join(&name);
                write_system(&path, p, m, &eqs)?;

                let (status, code, ms, timed_out, deg, rows, cols, log_name, basis_len, zero_dim) = if available {
                    let (text, code, ms, timed_out) = run_one(&path);
                    let (deg, rows, cols) = parse_verbose(&text);
                    let (basis_len, zero_dim) = parse_basis(&text, m);
                    let log_name = format!("{which}-{}-m{m}-t{t}.log", kind.as_str());
                    let mut lf = std::fs::File::create(sysdir.join(&log_name))?;
                    lf.write_all(text.as_bytes())?;
                    let status = if timed_out {
                        "censored_timeout".to_string()
                    } else if code == Some(0) {
                        "solved".to_string()
                    } else {
                        format!("error_exit_{code:?}")
                    };
                    (status, code, ms, timed_out, deg, rows, cols, Some(log_name), basis_len, zero_dim)
                } else {
                    (
                        "obstructed_msolve_absent".to_string(),
                        None,
                        0u128,
                        false,
                        None,
                        None,
                        None,
                        None,
                        None,
                        None,
                    )
                };

                out.push(J::obj(vec![
                    ("presentation", J::s(which)),
                    ("kind", J::s(kind.as_str())),
                    ("p", J::U(p)),
                    ("m", J::U(m as u64)),
                    ("t", J::U(t as u64)),
                    ("c_top", J::U(fb.c_top)),
                    ("registered_in_protocol", J::Bool(registered)),
                    ("system_file", J::s(&format!("msolve-systems/{name}"))),
                    ("equations", J::U(eqs.len() as u64)),
                    ("variables", J::U(m as u64)),
                    ("max_input_degree", J::opt_u(max_input_degree.map(u64::from))),
                    ("status", J::s(&status)),
                    ("exit_code", J::opt_u(code.map(|c| c as u64))),
                    ("timed_out", J::Bool(timed_out)),
                    ("wall_ms_exploratory", J::U(ms as u64)),
                    ("f4_max_degree", J::opt_u(deg)),
                    ("max_matrix_rows", J::opt_u(rows)),
                    ("max_matrix_cols", J::opt_u(cols)),
                    ("basis_length", J::opt_u(basis_len)),
                    (
                        "zero_dimensional",
                        match zero_dim {
                            Some(b) => J::Bool(b),
                            None => J::Null,
                        },
                    ),
                    (
                        "log_file",
                        match log_name {
                            Some(l) => J::s(&format!("msolve-systems/{l}")),
                            None => J::Null,
                        },
                    ),
                ]));
            }
        }
    }
    Ok(J::obj(vec![
        ("msolve_binary", J::s(MSOLVE_BIN)),
        (
            "msolve_package_version",
            match msolve_package_version() {
                Some(v) => J::s(&v),
                None => J::Null,
            },
        ),
        (
            "msolve_pin_cpu",
            match std::env::var("GRAEFE_PIN_CPU") {
                Ok(c) if !c.is_empty() => J::s(&format!("taskset -c {c}")),
                _ => J::s("inherited from the parent process"),
            },
        ),
        ("msolve_available", J::Bool(available)),
        ("timeout_s", J::U(TIMEOUT_S)),
        ("cells", J::A(out)),
    ]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn graeffe_equations_vanish_on_a_genuine_member() {
        // A monic C with all roots in V must satisfy every equation of the graeffe presentation.
        let p = 12289u64;
        let mut f = Fp::new(p);
        let t = 3u32;
        let fb = tower::build_factor_base(&mut f, Kind::Kummer, t, 3, 9).unwrap();
        let m = 2usize;
        let eqs = equations(p, m, t, false, fb.c_top, "graeffe");
        let roots = vec![fb.v[0], fb.v[1]];
        let c = crate::poly::from_roots(&mut f, &roots);
        let e: Vec<u64> = c[..m].to_vec();
        for (j, eq) in eqs.iter().enumerate() {
            let mut acc = 0u64;
            for (mono, coef) in &eq.terms {
                let mut term = *coef;
                for (i, &ex) in mono.iter().enumerate().take(m) {
                    for _ in 0..ex {
                        term = f.raw_mul(term, e[i]);
                    }
                }
                acc = f.raw_add(acc, term);
            }
            assert_eq!(acc, 0, "equation {j} must vanish on a member");
        }
    }

    #[test]
    fn qring_equations_vanish_on_a_squarefree_member_only() {
        let p = 12289u64;
        let mut f = Fp::new(p);
        let t = 3u32;
        let fb = tower::build_factor_base(&mut f, Kind::Kummer, t, 3, 9).unwrap();
        let m = 2usize;
        let eqs = equations(p, m, t, false, fb.c_top, "qring");
        let eval = |f: &mut Fp, eqs: &[MPoly], e: &[u64]| -> Vec<u64> {
            eqs.iter()
                .map(|eq| {
                    let mut acc = 0u64;
                    for (mono, coef) in &eq.terms {
                        let mut term = *coef;
                        for (i, &ex) in mono.iter().enumerate().take(e.len()) {
                            for _ in 0..ex {
                                term = f.raw_mul(term, e[i]);
                            }
                        }
                        acc = f.raw_add(acc, term);
                    }
                    acc
                })
                .collect()
        };
        let distinct = crate::poly::from_roots(&mut f, &[fb.v[0], fb.v[1]]);
        assert!(eval(&mut f, &eqs, &distinct[..m]).iter().all(|&v| v == 0));
        let repeated = crate::poly::from_roots(&mut f, &[fb.v[0], fb.v[0]]);
        assert!(
            eval(&mut f, &eqs, &repeated[..m]).iter().any(|&v| v != 0),
            "the quotient-ring presentation must reject a repeated root"
        );
    }

    #[test]
    fn rendering_is_deterministic_and_parseable_shape() {
        let (coeffs, _) = symbolic::graeffe_coeffs(12289, 2, 2, false);
        let s1 = symbolic::render_msolve(&coeffs[0], 2);
        let s2 = symbolic::render_msolve(&coeffs[0], 2);
        assert_eq!(s1, s2);
        assert!(!s1.contains("e2"), "only e0,e1 may appear: {s1}");
        assert!(s1.contains('e'), "{s1}");
    }

    #[test]
    fn verbose_and_basis_parsers_read_the_real_format() {
        // Shapes copied from msolve 0.9.4 `-v 2 -g 2` output.
        let text = "deg     sel   pairs        mat          density            new data         time(rd) in sec (real|cpu)\n\
                     1     2     1          2 x 5          50.00%        2 new       0 zero         0.00 | 0.00\n\
                     2     1     0          4 x 9          10.00%        1 new       3 zero         0.00 | 0.00\n\
                     reduce final basis        2 x 3          66.67%        2 new       0 zero         0.00 | 0.00\n\
                     max. matrix data                  4 x 9 (10.000%)\n\
                     #length of basis:      2 elements sorted by increasing leading monomials\n\
                     [1*e1^2+12288,\n\
                     1*e0^2+12288]:\n";
        assert_eq!(parse_verbose(text), (Some(2), Some(4), Some(9)));
        assert_eq!(parse_basis(text, 2), (Some(2), Some(true)));
        assert_eq!(pure_power_var("e12^3"), Some(12));
        assert_eq!(pure_power_var("e0*e1"), None);
        assert_eq!(pure_power_var("1"), None);
        let mixed = "#length of basis:      2 elements\n[e0*e1+3,\n1*e0^2+1]:\n";
        assert_eq!(parse_basis(mixed, 2), (Some(2), Some(false)));
    }
}
