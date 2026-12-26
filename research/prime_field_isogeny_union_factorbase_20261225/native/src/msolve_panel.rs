#![forbid(unsafe_code)]

use crate::ec::{gen_curve_for_fixed_prime, Curve};
use crate::fp::{fp_add, fp_inv, fp_mul, fp_neg, fp_pow, Poly};
use crate::rng::SplitMix64;
use crate::velu::find_velu_isogenies;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

/// Parsed msolve 0.11.0 F4 run metrics and reduced Groebner basis.
#[derive(Clone, Debug)]
pub struct MsolveRun {
    pub wall_s: f64,
    pub max_rows: u64,
    pub max_cols: u64,
    pub max_cells: u64,
    pub rows_reduced: u64,
    pub zero_reductions: u64,
    pub gb_len: usize,
    pub gb_polys: Vec<String>,
    pub censored: bool,
}

/// One Panel 3 comparison record: Direct E_0 S_3 vs Coupled E_0 + psi_ell(E_0) S_3.
#[derive(Clone, Debug)]
pub struct Panel3Record {
    pub p: u64,
    pub n: u64,
    pub ell: u64,
    pub target_idx: usize,
    pub a0: u64,
    pub b0: u64,
    pub a1: u64,
    pub b1: u64,
    pub x_q0: u64,
    pub x_q1: u64,
    pub fb_size: usize,
    pub direct_roots_count: usize,
    pub coupled_roots_count: usize,
    pub solution_set_exact_parity: bool,
    pub x_projection_gb_identical: bool,
    pub planted_root_found: bool,
    pub direct: MsolveRun,
    pub coupled: MsolveRun,
    pub cell_blowup_ratio: f64,
    pub rows_reduced_ratio: f64,
}

fn poly_from_roots(roots: &[u64], p: u64) -> Poly {
    let mut acc = Poly::one(p);
    for &r in roots {
        let lin = Poly::new(vec![fp_neg(r % p, p), 1], p);
        acc = acc.mul(&lin);
    }
    acc
}

fn fmt_univariate(poly: &Poly, var: &str) -> String {
    let mut parts = Vec::new();
    for d in (0..poly.coeffs.len()).rev() {
        let c = poly.coeffs[d];
        if c == 0 {
            continue;
        }
        match d {
            0 => parts.push(format!("{c}")),
            1 => parts.push(format!("{c}*{var}")),
            _ => parts.push(format!("{c}*{var}^{d}")),
        }
    }
    if parts.is_empty() {
        "0".to_string()
    } else {
        parts.join(" + ")
    }
}

/// Format Semaev's exact S_3^{(E)}(v1, v2, x3) over F_p in expanded form for msolve.
fn fmt_s3_expanded(v1: &str, v2: &str, x3: u64, a: u64, b: u64, p: u64) -> String {
    let mut terms: BTreeMap<(usize, usize), u64> = BTreeMap::new();
    let mut add = |e1: usize, e2: usize, c: i128| {
        let m = p as i128;
        let mut r = c % m;
        if r < 0 {
            r += m;
        }
        let slot = terms.entry((e1, e2)).or_insert(0);
        *slot = fp_add(*slot, r as u64, p);
    };
    let x3i = x3 as i128;
    let ai = a as i128;
    let bi = b as i128;

    add(2, 2, 1);
    add(2, 1, -2 * x3i);
    add(1, 2, -2 * x3i);
    add(2, 0, x3i * x3i);
    add(1, 1, -2 * x3i * x3i - 2 * ai);
    add(0, 2, x3i * x3i);
    add(1, 0, -2 * ai * x3i - 4 * bi);
    add(0, 1, -2 * ai * x3i - 4 * bi);
    add(0, 0, ai * ai - 4 * bi * x3i);

    let mut parts = Vec::new();
    for (&(e1, e2), &c) in terms.iter().rev() {
        if c == 0 {
            continue;
        }
        let mut s = format!("{c}");
        if e1 == 1 {
            s.push_str(&format!("*{v1}"));
        } else if e1 > 1 {
            s.push_str(&format!("*{v1}^{e1}"));
        }
        if e2 == 1 {
            s.push_str(&format!("*{v2}"));
        } else if e2 > 1 {
            s.push_str(&format!("*{v2}^{e2}"));
        }
        parts.push(s);
    }
    if parts.is_empty() {
        "0".to_string()
    } else {
        parts.join(" + ")
    }
}

/// Format rational Velu equation `u * h(x)^2 - N(x) = 0` over F_p in expanded form.
fn fmt_velu_eq(uvar: &str, xvar: &str, h2: &Poly, num_x: &Poly, p: u64) -> String {
    let mut parts = Vec::new();
    for d in (0..h2.coeffs.len()).rev() {
        let c = h2.coeffs[d];
        if c == 0 {
            continue;
        }
        match d {
            0 => parts.push(format!("{c}*{uvar}")),
            1 => parts.push(format!("{c}*{uvar}*{xvar}")),
            _ => parts.push(format!("{c}*{uvar}*{xvar}^{d}")),
        }
    }
    for d in (0..num_x.coeffs.len()).rev() {
        let c = fp_neg(num_x.coeffs[d], p);
        if c == 0 {
            continue;
        }
        match d {
            0 => parts.push(format!("{c}")),
            1 => parts.push(format!("{c}*{xvar}")),
            _ => parts.push(format!("{c}*{xvar}^{d}")),
        }
    }
    if parts.is_empty() {
        "0".to_string()
    } else {
        parts.join(" + ")
    }
}

fn parse_u64_after(text: &str, marker: &str) -> u64 {
    for line in text.lines() {
        if let Some(pos) = line.find(marker) {
            let rest = line[pos + marker.len()..].trim();
            if let Some(tok) = rest.split_whitespace().next() {
                if let Ok(v) = tok.parse::<u64>() {
                    return v;
                }
            }
        }
    }
    0
}

fn parse_max_matrix(text: &str) -> (u64, u64) {
    for line in text.lines() {
        if let Some(pos) = line.find("max. matrix data") {
            let rest = line[pos + "max. matrix data".len()..].trim();
            let toks: Vec<&str> = rest.split_whitespace().collect();
            if toks.len() >= 3 && toks[1] == "x" {
                let r = toks[0].parse::<u64>().unwrap_or(0);
                let c = toks[2].parse::<u64>().unwrap_or(0);
                return (r, c);
            }
        }
    }
    (0, 0)
}

fn parse_gb_polys(out_text: &str) -> Vec<String> {
    let mut body = String::new();
    for line in out_text.lines() {
        let t = line.trim();
        if t.starts_with('#') || t.is_empty() {
            continue;
        }
        body.push_str(t);
    }
    let trimmed = body
        .trim()
        .trim_start_matches('[')
        .trim_end_matches(':')
        .trim_end_matches(']');
    if trimmed.is_empty() {
        return Vec::new();
    }
    trimmed
        .split(',')
        .map(|s| s.trim().to_string())
        .filter(|s| !s.is_empty())
        .collect()
}

/// Evaluate a parsed msolve polynomial string (e.g. `1*x1^2+99*x1^1`) at variable assignment mod `p`.
fn eval_msolve_poly(poly_str: &str, vars: &[(&str, u64)], p: u64) -> u64 {
    let s = poly_str.replace(' ', "");
    if s.is_empty() {
        return 0;
    }
    // Split into signed terms on '+' or '-'
    let mut terms: Vec<(bool, &str)> = Vec::new();
    let bytes = s.as_bytes();
    let mut start = 0usize;
    let mut neg = false;
    let mut i = 0usize;
    if bytes[0] == b'-' {
        neg = true;
        start = 1;
        i = 1;
    } else if bytes[0] == b'+' {
        start = 1;
        i = 1;
    }
    while i < bytes.len() {
        if bytes[i] == b'+' || bytes[i] == b'-' {
            terms.push((neg, &s[start..i]));
            neg = bytes[i] == b'-';
            start = i + 1;
        }
        i += 1;
    }
    if start < bytes.len() {
        terms.push((neg, &s[start..]));
    }

    let mut total = 0u64;
    for (is_neg, term) in terms {
        let mut val = 1u64;
        for factor in term.split('*') {
            if let Some((base, exp_s)) = factor.split_once('^') {
                let exp: u64 = exp_s.parse().expect("bad exponent in msolve GB");
                let bval = if let Some(&(_, v)) = vars.iter().find(|&&(name, _)| name == base) {
                    v
                } else {
                    base.parse::<u64>().expect("bad base in msolve GB") % p
                };
                val = fp_mul(val, fp_pow(bval, exp, p), p);
            } else if let Some(&(_, v)) = vars.iter().find(|&&(name, _)| name == factor) {
                val = fp_mul(val, v, p);
            } else {
                let c: u64 = factor.parse::<u64>().expect("bad coeff in msolve GB") % p;
                val = fp_mul(val, c, p);
            }
        }
        if is_neg {
            total = fp_add(total, fp_neg(val, p), p);
        } else {
            total = fp_add(total, val, p);
        }
    }
    total
}

fn run_msolve_once(system_str: &str, tag: &str, timeout_s: u64) -> MsolveRun {
    let pid = std::process::id();
    let in_path = std::env::temp_dir().join(format!("piuf_{pid}_{tag}.ms"));
    let out_path = std::env::temp_dir().join(format!("piuf_{pid}_{tag}.out"));
    fs::write(&in_path, system_str).expect("failed writing msolve input");

    let t0 = Instant::now();
    let mut child = Command::new("msolve")
        .args([
            "-v",
            "2",
            "-g",
            "2",
            "-t",
            "1",
            "-f",
            in_path.to_str().unwrap(),
            "-o",
            out_path.to_str().unwrap(),
        ])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("failed to spawn msolve 0.11.0");

    let deadline = Duration::from_secs(timeout_s);
    let mut censored = false;
    loop {
        if let Some(_status) = child.try_wait().expect("msolve try_wait failed") {
            break;
        }
        if t0.elapsed() >= deadline {
            let _ = child.kill();
            censored = true;
            break;
        }
        std::thread::sleep(Duration::from_millis(5));
    }
    let output = child.wait_with_output().expect("msolve wait failed");
    let wall_s = t0.elapsed().as_secs_f64();

    let combined = format!(
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    let (max_rows, max_cols) = parse_max_matrix(&combined);
    let rows_reduced = parse_u64_after(&combined, "#rows reduced");
    let zero_reductions = parse_u64_after(&combined, "#zero reductions");
    let out_text = fs::read_to_string(&out_path).unwrap_or_default();
    let gb_polys = if censored {
        Vec::new()
    } else {
        parse_gb_polys(&out_text)
    };
    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);

    MsolveRun {
        wall_s,
        max_rows,
        max_cols,
        max_cells: max_rows * max_cols,
        rows_reduced,
        zero_reductions,
        gb_len: gb_polys.len(),
        gb_polys,
        censored,
    }
}

/// Run Panel 3 across `primes x degrees x targets_per_pair` using live `msolve 0.11.0`.
pub fn run_panel3_msolve(
    primes: &[u64],
    degrees: &[u64],
    fb_size: usize,
    targets_per_pair: usize,
    timeout_s: u64,
    rng_curves: &mut SplitMix64,
    rng_targets: &mut SplitMix64,
) -> Vec<Panel3Record> {
    let mut records = Vec::new();
    let mut call_id = 0usize;

    for &p in primes {
        for &ell in degrees {
            // Find ordinary non-anomalous prime-order curve over F_p with explicit ell-isogeny
            let (e0, step) = loop {
                let c: Curve = gen_curve_for_fixed_prime(p, ell, rng_curves);
                let isos = find_velu_isogenies(&c, ell, rng_curves);
                if let Some(st) = isos.into_iter().next() {
                    if st.codomain.j != c.j {
                        break (c, st);
                    }
                }
            };
            let e1 = step.codomain;

            // Choose F_0 = first `fb_size` canonical points on E_0(F_p)
            let pts = e0.enumerate_canonical_pairs();
            assert!(pts.len() >= fb_size + 2);
            let f0_pts = &pts[..fb_size];
            let f0_xs: Vec<u64> = f0_pts.iter().map(|pt| pt.x).collect();
            let v0_poly = poly_from_roots(&f0_xs, p);

            let psi_x = |x: u64| -> u64 {
                let nx = step.num_x.eval(x);
                let h2x = step.h2.eval(x);
                fp_mul(nx, fp_inv(h2x, p), p)
            };

            let mut used_pairs = BTreeSet::new();
            for t_idx in 0..targets_per_pair {
                // Pick distinct planted pair (P_1, P_2) from F_0 so Q = P_1 + P_2 is non-zero
                let (i1, i2) = loop {
                    let a = (rng_targets.gen_range(fb_size as u64)) as usize;
                    let b = (rng_targets.gen_range(fb_size as u64)) as usize;
                    if a != b {
                        let key = (a.min(b), a.max(b));
                        if !used_pairs.contains(&key) {
                            used_pairs.insert(key);
                            break key;
                        }
                    }
                };
                let p1 = f0_pts[i1];
                let p2 = f0_pts[i2];
                let q0 = e0.add(p1, p2);
                assert!(!q0.inf);
                let q1 = step.eval(q0);
                assert!(!q1.inf && e1.is_on_curve(q1));
                assert_eq!(q1.x, psi_x(q0.x));

                let sys_direct = format!(
                    "x1, x2\n{}\n{},\n{},\n{}\n",
                    p,
                    fmt_s3_expanded("x1", "x2", q0.x, e0.a, e0.b, p),
                    fmt_univariate(&v0_poly, "x1"),
                    fmt_univariate(&v0_poly, "x2"),
                );

                let sys_coupled = format!(
                    "u1, u2, x1, x2\n{}\n{},\n{},\n{},\n{},\n{},\n{}\n",
                    p,
                    fmt_s3_expanded("x1", "x2", q0.x, e0.a, e0.b, p),
                    fmt_univariate(&v0_poly, "x1"),
                    fmt_univariate(&v0_poly, "x2"),
                    fmt_velu_eq("u1", "x1", &step.h2, &step.num_x, p),
                    fmt_velu_eq("u2", "x2", &step.h2, &step.num_x, p),
                    fmt_s3_expanded("u1", "u2", q1.x, e1.a, e1.b, p),
                );

                call_id += 1;
                let direct = run_msolve_once(&sys_direct, &format!("d_{call_id}"), timeout_s);
                let coupled = run_msolve_once(&sys_coupled, &format!("c_{call_id}"), timeout_s);

                assert!(
                    !direct.censored && !coupled.censored,
                    "msolve timed out on p={p} ell={ell}"
                );
                assert!(
                    direct.max_cells > 0 && coupled.max_cells > 0,
                    "msolve failed to parse matrix on p={p} ell={ell}"
                );

                // Exact solution-set parity check over all |F_0|^2 pairs
                let mut direct_roots = BTreeSet::new();
                let mut coupled_roots = BTreeSet::new();
                for &x1 in &f0_xs {
                    let u1 = psi_x(x1);
                    for &x2 in &f0_xs {
                        let u2 = psi_x(x2);
                        let d_ok = direct
                            .gb_polys
                            .iter()
                            .all(|g| eval_msolve_poly(g, &[("x1", x1), ("x2", x2)], p) == 0);
                        if d_ok {
                            direct_roots.insert((x1, x2));
                        }
                        let c_ok = coupled.gb_polys.iter().all(|g| {
                            eval_msolve_poly(
                                g,
                                &[("u1", u1), ("u2", u2), ("x1", x1), ("x2", x2)],
                                p,
                            ) == 0
                        });
                        if c_ok {
                            coupled_roots.insert((x1, x2));
                        }
                    }
                }

                let planted_found =
                    direct_roots.contains(&(p1.x, p2.x)) && direct_roots.contains(&(p2.x, p1.x));
                let exact_parity = direct_roots == coupled_roots && !direct_roots.is_empty();

                // Check exact equality of (x1, x2)-only polynomials in Coupled GB vs Direct GB
                let mut coupled_x_only: Vec<String> = coupled
                    .gb_polys
                    .iter()
                    .filter(|s| !s.contains("u1") && !s.contains("u2"))
                    .cloned()
                    .collect();
                let mut direct_sorted = direct.gb_polys.clone();
                coupled_x_only.sort();
                direct_sorted.sort();
                let x_proj_identical = coupled_x_only == direct_sorted;

                let cell_blowup_ratio =
                    (coupled.max_cells as f64) / (direct.max_cells as f64);
                let rows_reduced_ratio =
                    (coupled.rows_reduced as f64) / (direct.rows_reduced as f64);

                records.push(Panel3Record {
                    p,
                    n: e0.n,
                    ell,
                    target_idx: t_idx,
                    a0: e0.a,
                    b0: e0.b,
                    a1: e1.a,
                    b1: e1.b,
                    x_q0: q0.x,
                    x_q1: q1.x,
                    fb_size,
                    direct_roots_count: direct_roots.len(),
                    coupled_roots_count: coupled_roots.len(),
                    solution_set_exact_parity: exact_parity,
                    x_projection_gb_identical: x_proj_identical,
                    planted_root_found: planted_found,
                    direct,
                    coupled,
                    cell_blowup_ratio,
                    rows_reduced_ratio,
                });
            }
        }
    }

    records
}
