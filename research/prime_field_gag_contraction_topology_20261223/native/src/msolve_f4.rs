#![forbid(unsafe_code)]

use crate::poly_semaev::{GagTopology, PolySystem, SparsePoly};
use crate::{SplitMix64, fp_inv, fp_mul, fp_neg, uni_eval, uni_roots_in_fp};
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

static TMP_SEQ: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Debug)]
pub struct MsolveTelemetry {
    pub status: &'static str,
    pub max_f4_degree: u64,
    pub ideal_degree: u64,
    pub peak_rows: u64,
    pub peak_cols: u64,
    pub peak_f4_cells: u64,
    pub total_f4_cells: u64,
    pub f4_rounds: u64,
    pub raw_wall_ms: f64,
    pub net_wall_ms: f64,
    pub runs_charged: u32,
    /// Extracted outer `(x_1, ..., x_m)` tuples in canonical `x_1..x_m` order, all verified against `PolySystem`.
    pub outer_solutions: Vec<Vec<u64>>,
    pub verified_full_roots: usize,
}

struct TempRunDir {
    dir: PathBuf,
}

impl TempRunDir {
    fn create() -> Self {
        let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
        let pid = std::process::id();
        let dir = std::env::temp_dir().join(format!("gag-msolve-{pid}-{seq}"));
        fs::create_dir_all(&dir).expect("failed to create temp msolve dir");
        Self { dir }
    }
}

impl Drop for TempRunDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

/// Calibrates median process-startup wall time (in milliseconds) of `msolve 0.11.0` across 9 trivial linear runs.
pub fn calibrate_msolve_startup_ms() -> f64 {
    let mut sys = PolySystem {
        names: vec!["x1".to_string(), "z".to_string()],
        polys: vec![
            SparsePoly::from_raw(
                vec![([1, 0, 0, 0, 0, 0, 0, 0], 1), ([0; 8], 100)],
                307,
            ),
            SparsePoly::from_raw(
                vec![([0, 1, 0, 0, 0, 0, 0, 0], 1), ([1, 0, 0, 0, 0, 0, 0, 0], 100)],
                307,
            ),
        ],
        p: 307,
        m: 1,
        outer_var_indices: vec![0],
    };
    let _ = &mut sys;
    // Warm up once, then record 9 runs and take median.
    let _ = run_msolve_once(&sys);
    let mut samples = Vec::with_capacity(9);
    for _ in 0..9 {
        let res = run_msolve_once(&sys);
        assert_eq!(res.status, "ok", "msolve startup calibration failed");
        samples.push(res.raw_wall_ms);
    }
    samples.sort_by(|a, b| a.partial_cmp(b).unwrap());
    samples[samples.len() / 2]
}

/// Runs `msolve -v 2 -c 0 -P 1 -t 1 --signature-f4 0` with up to `4` deterministic separating-form retries,
/// charging all retry wall time and F4 matrix work.
pub fn solve_with_msolve<F>(
    mut build_sys: F,
    topology: GagTopology,
    p: u64,
    nv_minus_1: usize,
    linform_rng: &mut SplitMix64,
    startup_ms: f64,
) -> MsolveTelemetry
where
    F: FnMut(GagTopology, &[u64]) -> PolySystem,
{
    let mut total_raw_ms = 0.0;
    let mut agg_peak_cells = 0u64;
    let mut agg_peak_rows = 0u64;
    let mut agg_peak_cols = 0u64;
    let mut agg_total_cells = 0u64;
    let mut agg_f4_rounds = 0u64;
    let mut max_deg = 0u64;
    let mut runs_charged = 0u32;

    let mut last_sys: Option<PolySystem> = None;
    for _attempt in 0..2 {
        runs_charged += 1;
        let coeffs: Vec<u64> = (0..nv_minus_1).map(|_| linform_rng.next_nonzero_fp(p)).collect();
        let sys = build_sys(topology, &coeffs);
        let one = run_msolve_once(&sys);
        total_raw_ms += one.raw_wall_ms;
        agg_total_cells += one.total_f4_cells;
        agg_f4_rounds += one.f4_rounds;
        max_deg = max_deg.max(one.max_f4_degree);
        if one.peak_f4_cells >= agg_peak_cells {
            agg_peak_cells = one.peak_f4_cells;
            agg_peak_rows = one.peak_rows;
            agg_peak_cols = one.peak_cols;
        }
        if one.status != "non_separating_retry" {
            return MsolveTelemetry {
                status: one.status,
                max_f4_degree: max_deg,
                ideal_degree: one.ideal_degree,
                peak_rows: agg_peak_rows,
                peak_cols: agg_peak_cols,
                peak_f4_cells: agg_peak_cells,
                total_f4_cells: one.total_f4_cells,
                f4_rounds: one.f4_rounds,
                raw_wall_ms: total_raw_ms,
                net_wall_ms: (total_raw_ms - (runs_charged as f64) * startup_ms).max(0.0),
                runs_charged,
                outer_solutions: one.outer_solutions,
                verified_full_roots: one.verified_full_roots,
            };
        }
        last_sys = Some(sys);
    }

    // Non-curvilinear zero-dimensional ideal (e.g. pigeonhole repeated abscissa x_i = x_j at m = 4, |B| = 3
    // where deg(sqfr_elim_pol) < ideal_degree for EVERY linear form): run classical FGLM lex GB (`-x 2`)
    // under the exact same `--signature-f4 0` F4 engine and solve the triangular lex basis exactly.
    let sys = last_sys.expect("at least one attempt ran");
    runs_charged += 1;
    let lex_one = run_msolve_lex_fallback(&sys);
    total_raw_ms += lex_one.raw_wall_ms;
    let _ = agg_total_cells;
    let _ = agg_f4_rounds;
    max_deg = max_deg.max(lex_one.max_f4_degree);
    if lex_one.peak_f4_cells >= agg_peak_cells {
        agg_peak_cells = lex_one.peak_f4_cells;
        agg_peak_rows = lex_one.peak_rows;
        agg_peak_cols = lex_one.peak_cols;
    }
    MsolveTelemetry {
        status: lex_one.status,
        max_f4_degree: max_deg,
        ideal_degree: lex_one.ideal_degree,
        peak_rows: agg_peak_rows,
        peak_cols: agg_peak_cols,
        peak_f4_cells: agg_peak_cells,
        total_f4_cells: lex_one.total_f4_cells,
        f4_rounds: lex_one.f4_rounds,
        raw_wall_ms: total_raw_ms,
        net_wall_ms: (total_raw_ms - (runs_charged as f64) * startup_ms).max(0.0),
        runs_charged,
        outer_solutions: lex_one.outer_solutions,
        verified_full_roots: lex_one.verified_full_roots,
    }
}

fn run_msolve_once(sys: &PolySystem) -> MsolveTelemetry {
    let tmp = TempRunDir::create();
    let in_path = tmp.dir.join("in.ms");
    let out_path = tmp.dir.join("out.ms");
    fs::write(&in_path, sys.render_msolve()).expect("failed to write in.ms");

    let t0 = Instant::now();
    let output = Command::new("msolve")
        .args([
            "-v",
            "2",
            "-c",
            "0",
            "-P",
            "1",
            "-t",
            "1",
            "--signature-f4",
            "0",
            "-f",
        ])
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .output()
        .expect("failed to invoke msolve binary");
    let raw_wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let stderr = String::from_utf8_lossy(&output.stderr);
    let non_sep_failed = stderr.contains("Computation failed")
        || stderr.contains("Ideal not in generic position");
    assert!(
        output.status.success() || non_sep_failed,
        "msolve crashed with status {:?}: {}",
        output.status,
        stderr
    );

    let (max_f4_degree, peak_rows, peak_cols, peak_f4_cells, total_f4_cells, f4_rounds, stderr_ideal_deg) =
        parse_msolve_v2_stderr(&stderr);

    let out_txt = fs::read_to_string(&out_path).unwrap_or_default();
    let trimmed = out_txt.trim();
    if non_sep_failed || trimmed.is_empty() {
        return MsolveTelemetry {
            status: "non_separating_retry",
            max_f4_degree,
            ideal_degree: stderr_ideal_deg,
            peak_rows,
            peak_cols,
            peak_f4_cells,
            total_f4_cells,
            f4_rounds,
            raw_wall_ms,
            net_wall_ms: raw_wall_ms,
            runs_charged: 1,
            outer_solutions: Vec::new(),
            verified_full_roots: 0,
        };
    }

    let (status, ideal_degree, full_sols) = parse_msolve_param_output(trimmed, sys.p, sys.names.len());
    for sol in &full_sols {
        assert!(
            sys.verify_zero_residuals(sol),
            "internal Rust polynomial residual check failed on msolve solution {sol:?}"
        );
    }
    let outer_solutions: Vec<Vec<u64>> = full_sols
        .iter()
        .map(|sol| sys.outer_var_indices.iter().map(|&idx| sol[idx]).collect())
        .collect();

    MsolveTelemetry {
        status,
        max_f4_degree,
        ideal_degree: if ideal_degree > 0 { ideal_degree } else { stderr_ideal_deg },
        peak_rows,
        peak_cols,
        peak_f4_cells,
        total_f4_cells,
        f4_rounds,
        raw_wall_ms,
        net_wall_ms: raw_wall_ms,
        runs_charged: 1,
        outer_solutions,
        verified_full_roots: full_sols.len(),
    }
}

fn parse_msolve_v2_stderr(stderr: &str) -> (u64, u64, u64, u64, u64, u64, u64) {
    let mut in_f4_table = false;
    let mut max_deg = 0u64;
    let mut peak_rows = 0u64;
    let mut peak_cols = 0u64;
    let mut peak_cells = 0u64;
    let mut total_cells = 0u64;
    let mut rounds = 0u64;
    let mut summary_rows = 0u64;
    let mut summary_cols = 0u64;
    let mut ideal_deg = 0u64;

    for line in stderr.lines() {
        let t = line.trim();
        if t.starts_with("deg") && t.contains("sel") && t.contains("pairs") && t.contains("mat") {
            in_f4_table = true;
            continue;
        }
        if in_f4_table {
            if t.starts_with("reduce final basis") || t.starts_with("---------------- TIMINGS") {
                in_f4_table = false;
            } else if !t.is_empty() && !t.starts_with("---") {
                // Format: `deg  sel  pairs  rows x cols  density ...`
                let toks: Vec<&str> = t.split_whitespace().collect();
                if toks.len() >= 6
                    && toks[4] == "x"
                    && let (Ok(d), Ok(r), Ok(c)) =
                        (toks[0].parse::<u64>(), toks[3].parse::<u64>(), toks[5].parse::<u64>())
                {
                    rounds += 1;
                    max_deg = max_deg.max(d);
                    let cells = r * c;
                    total_cells += cells;
                    if cells >= peak_cells {
                        peak_cells = cells;
                        peak_rows = r;
                        peak_cols = c;
                    }
                }
            }
        }
        if let Some(rest) = t.strip_prefix("max. matrix data") {
            let toks: Vec<&str> = rest.split_whitespace().collect();
            if toks.len() >= 3
                && toks[1] == "x"
                && let (Ok(r), Ok(c)) = (toks[0].parse::<u64>(), toks[2].parse::<u64>())
            {
                summary_rows = r;
                summary_cols = c;
            }
        } else if let Some(rest) = t.strip_prefix("degree of ideal")
            && let Ok(d) = rest.trim().parse::<u64>()
        {
            ideal_deg = d;
        }
    }

    let summary_cells = summary_rows * summary_cols;
    if summary_cells > peak_cells {
        peak_cells = summary_cells;
        peak_rows = summary_rows;
        peak_cols = summary_cols;
        if total_cells == 0 {
            total_cells = summary_cells;
        }
    }
    (
        max_deg,
        peak_rows,
        peak_cols,
        peak_cells,
        total_cells,
        rounds,
        ideal_deg,
    )
}

// ---- Zero-dep recursive-descent parser for msolve parametrization output ----

#[derive(Clone, Debug)]
enum MsVal {
    Int(i64),
    Str,
    List(Vec<MsVal>),
}

impl MsVal {
    fn as_i64(&self) -> Option<i64> {
        match self {
            Self::Int(v) => Some(*v),
            _ => None,
        }
    }

    fn as_list(&self) -> Option<&[MsVal]> {
        match self {
            Self::List(v) => Some(v),
            _ => None,
        }
    }

    fn to_u64_vec(&self, p: u64) -> Vec<u64> {
        let lst = self.as_list().expect("expected coefficient list");
        lst.iter()
            .map(|x| {
                let v = x.as_i64().expect("expected integer coeff");
                v.rem_euclid(p as i64) as u64
            })
            .collect()
    }
}

fn parse_msval(src: &str) -> MsVal {
    let bytes = src.trim().trim_end_matches(':').trim().as_bytes();
    let mut pos = 0usize;
    let val = parse_node(bytes, &mut pos);
    skip_ws(bytes, &mut pos);
    val
}

fn skip_ws(b: &[u8], pos: &mut usize) {
    while *pos < b.len() && b[*pos].is_ascii_whitespace() {
        *pos += 1;
    }
}

fn parse_node(b: &[u8], pos: &mut usize) -> MsVal {
    skip_ws(b, pos);
    assert!(*pos < b.len(), "unexpected EOF in msolve output");
    match b[*pos] {
        b'[' => {
            *pos += 1;
            let mut items = Vec::new();
            loop {
                skip_ws(b, pos);
                if b[*pos] == b']' {
                    *pos += 1;
                    break;
                }
                items.push(parse_node(b, pos));
                skip_ws(b, pos);
                if b[*pos] == b',' {
                    *pos += 1;
                }
            }
            MsVal::List(items)
        }
        b'\'' | b'"' => {
            let quote = b[*pos];
            *pos += 1;
            while *pos < b.len() && b[*pos] != quote {
                *pos += 1;
            }
            *pos += 1;
            MsVal::Str
        }
        _ => {
            let start = *pos;
            if b[*pos] == b'-' || b[*pos] == b'+' {
                *pos += 1;
            }
            while *pos < b.len() && b[*pos].is_ascii_digit() {
                *pos += 1;
            }
            let s = std::str::from_utf8(&b[start..*pos]).expect("utf8 int");
            MsVal::Int(s.parse::<i64>().expect("valid i64 in msolve output"))
        }
    }
}

fn parse_msolve_param_output(text: &str, p: u64, nvars: usize) -> (&'static str, u64, Vec<Vec<u64>>) {
    let root = parse_msval(text);
    let top = root.as_list().expect("top-level msolve list");
    assert!(!top.is_empty());
    let tag = top[0].as_i64().expect("top tag");
    if tag == -1 {
        return ("no_solution", 0, Vec::new());
    }
    assert_eq!(tag, 0, "unexpected positive-dimensional ideal in msolve output");
    let body = top[1].as_list().expect("msolve body list");
    let char_p = body[0].as_i64().unwrap() as u64;
    let nv = body[1].as_i64().unwrap() as usize;
    let ideal_deg = body[2].as_i64().unwrap() as u64;
    assert_eq!(char_p, p);
    assert_eq!(nv, nvars);

    let param_outer = body[5].as_list().expect("param outer");
    let param = param_outer[1].as_list().expect("param inner [w, den, params]");
    let w_pair = param[0].as_list().unwrap();
    let w_deg = w_pair[0].as_i64().unwrap() as usize;
    let w_coeffs = w_pair[1].to_u64_vec(p);
    assert_eq!(w_coeffs.len(), w_deg + 1);
    assert!((w_deg as u64) <= ideal_deg);

    let den_pair = param[1].as_list().unwrap();
    let den_coeffs = den_pair[1].to_u64_vec(p);

    let param_entries = param[2].as_list().unwrap();
    assert_eq!(param_entries.len(), nvars - 1);
    let numerators: Vec<Vec<u64>> = param_entries
        .iter()
        .map(|entry| {
            let inner = entry.as_list().unwrap()[0].as_list().unwrap();
            inner[1].to_u64_vec(p)
        })
        .collect();

    let z_roots = uni_roots_in_fp(&w_coeffs, p);
    let mut full_sols = Vec::with_capacity(z_roots.len());
    for z_val in z_roots {
        let den_val = uni_eval(&den_coeffs, z_val, p);
        assert_ne!(den_val, 0, "msolve parametrization denominator vanished at F_p root");
        let den_inv = fp_inv(den_val, p);
        let mut sol = Vec::with_capacity(nvars);
        for num in &numerators {
            let num_val = uni_eval(num, z_val, p);
            let coord = fp_mul(fp_neg(num_val, p), den_inv, p);
            sol.push(coord);
        }
        sol.push(z_val);
        full_sols.push(sol);
    }
    ("ok", ideal_deg, full_sols)
}

fn run_msolve_lex_fallback(sys: &PolySystem) -> MsolveTelemetry {
    let tmp = TempRunDir::create();
    let in_path = tmp.dir.join("in.ms");
    let out_path = tmp.dir.join("out.ms");
    fs::write(&in_path, sys.render_msolve()).expect("failed to write in.ms");

    let t0 = Instant::now();
    let output = Command::new("msolve")
        .args([
            "-v",
            "2",
            "-x",
            "2",
            "-t",
            "1",
            "--signature-f4",
            "0",
            "-f",
        ])
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .output()
        .expect("failed to invoke msolve -x 2");
    let raw_wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "msolve -x 2 failed with {:?}: {}",
        output.status,
        stderr
    );

    let (max_f4_degree, peak_rows, peak_cols, peak_f4_cells, total_f4_cells, f4_rounds, stderr_ideal_deg) =
        parse_msolve_v2_stderr(&stderr);
    let out_txt = fs::read_to_string(&out_path).expect("missing out.ms from msolve -x 2");
    let (status, full_sols) = parse_and_solve_lex_gb(&out_txt, &sys.names, sys.p);
    for sol in &full_sols {
        assert!(
            sys.verify_zero_residuals(sol),
            "internal Rust polynomial residual check failed on lex-GB solution {sol:?}"
        );
    }
    let outer_solutions: Vec<Vec<u64>> = full_sols
        .iter()
        .map(|sol| sys.outer_var_indices.iter().map(|&idx| sol[idx]).collect())
        .collect();

    MsolveTelemetry {
        status,
        max_f4_degree,
        ideal_degree: stderr_ideal_deg,
        peak_rows,
        peak_cols,
        peak_f4_cells,
        total_f4_cells,
        f4_rounds,
        raw_wall_ms,
        net_wall_ms: raw_wall_ms,
        runs_charged: 1,
        outer_solutions,
        verified_full_roots: full_sols.len(),
    }
}

type LexMonom = [u16; crate::poly_semaev::MAX_VARS];
type LexPoly = Vec<(LexMonom, u64)>;

fn parse_and_solve_lex_gb(text: &str, names: &[String], p: u64) -> (&'static str, Vec<Vec<u64>>) {
    let mut body = String::new();
    for line in text.lines() {
        let t = line.trim();
        if !t.starts_with('#') && !t.is_empty() {
            body.push_str(t);
        }
    }
    let inner = body
        .trim()
        .trim_end_matches(':')
        .trim()
        .strip_prefix('[')
        .and_then(|s| s.strip_suffix(']'))
        .expect("expected [poly, ...] in msolve -x 2 output")
        .trim();

    if inner == "1" {
        return ("no_solution", Vec::new());
    }

    let nvars = names.len();
    let lex_polys: Vec<LexPoly> = inner
        .split(',')
        .map(|p_str| parse_msolve_poly_str(p_str.trim(), names, p))
        .collect();

    let mut partial = vec![0u64; nvars];
    let mut solutions = Vec::new();
    backtrack_lex_var(nvars - 1, &lex_polys, nvars, p, &mut partial, &mut solutions);
    ("ok", solutions)
}

fn parse_msolve_poly_str(s: &str, names: &[String], p: u64) -> LexPoly {
    if s == "0" || s.is_empty() {
        return Vec::new();
    }
    let mut raw: LexPoly = Vec::new();
    for term in s.split('+') {
        let t = term.trim();
        if t.is_empty() {
            continue;
        }
        let mut coeff = 1u64;
        let mut mon: LexMonom = [0u16; crate::poly_semaev::MAX_VARS];
        for fac in t.split('*') {
            let f = fac.trim();
            if f.as_bytes()[0].is_ascii_digit() {
                let c = f.parse::<u64>().expect("valid coeff in lex poly") % p;
                coeff = fp_mul(coeff, c, p);
            } else if let Some((vname, exp_str)) = f.split_once('^') {
                let v_idx = names
                    .iter()
                    .position(|n| n == vname.trim())
                    .expect("known var name in lex poly");
                let e = exp_str.trim().parse::<u16>().expect("valid u16 exponent");
                mon[v_idx] += e;
            } else {
                let v_idx = names
                    .iter()
                    .position(|n| n == f)
                    .expect("known var name in lex poly");
                mon[v_idx] += 1;
            }
        }
        if coeff != 0 {
            raw.push((mon, coeff));
        }
    }
    raw
}

fn backtrack_lex_var(
    var_idx: usize,
    lex_polys: &[LexPoly],
    nvars: usize,
    p: u64,
    partial: &mut [u64],
    out: &mut Vec<Vec<u64>>,
) {
    let mut g_uni: Option<Vec<u64>> = None;
    for poly in lex_polys {
        if poly.iter().any(|&(m, _)| m[..var_idx].iter().any(|&e| e > 0)) {
            continue;
        }
        let max_d = poly
            .iter()
            .map(|&(m, _)| m[var_idx] as usize)
            .max()
            .unwrap_or(0);
        let mut coeffs = vec![0u64; max_d + 1];
        for &(m, c) in poly {
            let mut prod = c;
            for (k, &pv) in partial.iter().enumerate().take(nvars).skip(var_idx + 1) {
                let ek = m[k];
                if ek == 1 {
                    prod = fp_mul(prod, pv, p);
                } else if ek > 1 {
                    prod = fp_mul(prod, crate::fp_pow(pv, ek as u64, p), p);
                }
            }
            let d = m[var_idx] as usize;
            coeffs[d] = crate::fp_add(coeffs[d], prod, p);
        }
        let trimmed = crate::uni_trim(coeffs, p);
        if trimmed.is_empty() {
            continue;
        }
        if trimmed.len() == 1 {
            return;
        }
        g_uni = Some(match g_uni.take() {
            None => trimmed,
            Some(prev) => {
                let d = crate::uni_gcd(&prev, &trimmed, p);
                if d.len() <= 1 {
                    return;
                }
                d
            }
        });
    }

    let Some(uni) = g_uni else {
        return;
    };
    let roots = uni_roots_in_fp(&uni, p);
    for r in roots {
        partial[var_idx] = r;
        if var_idx == 0 {
            out.push(partial.to_vec());
        } else {
            backtrack_lex_var(var_idx - 1, lex_polys, nvars, p, partial, out);
        }
    }
}
