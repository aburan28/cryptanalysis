//! Independent `msolve 0.11.0` drivers for:
//! 1. Binary Boolean F4 (`boolean` ring, `-g 2 -v 2 -t <thr>`) with exact F4 telemetry parsing
//!    and bounded DPLL witness enumeration.
//! 2. Prime-field DRL F4 (`-g 2 -v 2 -t 1 --signature-f4 0`) on S_4(x_1, x_2, x_3, x_R) + M_B(x_i)
//!    with exact F4 telemetry parsing and 100% exhaustive solution-set parity over B^3.

use crate::anf::{Anf, BooleanSystem};
use crate::fp_curve::{mod_add, mod_mul, mod_pow, TriPolyFp};
use std::collections::{BTreeMap, BTreeSet};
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
        let dir = std::env::temp_dir().join(format!("galois-dreg-msolve-{pid}-{seq}"));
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
pub struct MsolveBoolRun {
    pub unsat: bool,
    pub max_f4_degree: u32,
    pub peak_rows: u64,
    pub peak_cols: u64,
    pub peak_f4_cells: u64,
    pub total_f4_cells: u64,
    pub f4_rounds: u64,
    pub peak_density_pct: f64,
    pub basis_size: usize,
    pub wall_ms: f64,
    pub planted_residuals_zero: bool,
    pub gb_exhausted: bool,
    pub outer_solutions: BTreeSet<Vec<u32>>,
    pub planted_recovered: bool,
}

#[derive(Clone, Debug)]
pub struct MsolveFpRun {
    pub unsat: bool,
    pub max_f4_degree: u32,
    pub peak_rows: u64,
    pub peak_cols: u64,
    pub peak_f4_cells: u64,
    pub total_f4_cells: u64,
    pub f4_rounds: u64,
    pub peak_density_pct: f64,
    pub basis_size: usize,
    pub wall_ms: f64,
    pub gb_solutions_in_b3: BTreeSet<[u64; 3]>,
}

fn parse_msolve_telemetry(log: &str) -> (u32, u64, u64, u64, u64, u64, f64) {
    let mut max_deg = 0u32;
    let mut peak_rows = 0u64;
    let mut peak_cols = 0u64;
    let mut peak_cells = 0u64;
    let mut total_cells = 0u64;
    let mut f4_rounds = 0u64;
    let mut peak_density_pct = 0.0f64;

    for line in log.lines() {
        let t = line.trim();
        if let Some(rest) = t.strip_prefix("max. matrix data") {
            let tokens: Vec<&str> = rest.split_whitespace().collect();
            if tokens.len() >= 3 && tokens[1] == "x" {
                if let (Ok(r), Ok(c)) = (tokens[0].parse::<u64>(), tokens[2].parse::<u64>()) {
                    let cells = r.saturating_mul(c);
                    if cells >= peak_cells {
                        peak_cells = cells;
                        peak_rows = r;
                        peak_cols = c;
                        if let Some(pct_tok) = tokens.get(3) {
                            let clean =
                                pct_tok.trim_matches(|ch| ch == '(' || ch == ')' || ch == '%');
                            if let Ok(pct) = clean.parse::<f64>() {
                                peak_density_pct = pct;
                            }
                        }
                    }
                }
            }
            continue;
        }
        let tokens: Vec<&str> = t.split_whitespace().collect();
        if tokens.len() >= 7 && tokens[4] == "x" {
            if let (Ok(deg), Ok(rows), Ok(cols)) = (
                tokens[0].parse::<u32>(),
                tokens[3].parse::<u64>(),
                tokens[5].parse::<u64>(),
            ) {
                f4_rounds += 1;
                max_deg = max_deg.max(deg);
                let cells = rows.saturating_mul(cols);
                total_cells = total_cells.saturating_add(cells);
                if cells >= peak_cells {
                    peak_cells = cells;
                    peak_rows = rows;
                    peak_cols = cols;
                    let pct_clean = tokens[6].trim_end_matches('%');
                    if let Ok(pct) = pct_clean.parse::<f64>() {
                        peak_density_pct = pct;
                    }
                }
            }
        }
    }
    (
        max_deg,
        peak_rows,
        peak_cols,
        peak_cells,
        total_cells,
        f4_rounds,
        peak_density_pct,
    )
}

fn format_boolean_msolve(sys: &BooleanSystem) -> String {
    let mut out = String::with_capacity(sys.polys.len() * 64);
    for v in 0..sys.nvars {
        if v > 0 {
            out.push_str(", ");
        }
        out.push('v');
        out.push_str(&v.to_string());
    }
    out.push_str("\nboolean\n");
    for (pi, poly) in sys.polys.iter().enumerate() {
        if pi > 0 {
            out.push_str(",\n");
        }
        if poly.0.is_empty() {
            out.push('0');
            continue;
        }
        for (ti, &m) in poly.0.iter().enumerate() {
            if ti > 0 {
                out.push_str(" + ");
            }
            if m == 0 {
                out.push('1');
            } else {
                let mut first = true;
                for v in 0..sys.nvars {
                    if (m >> v) & 1 == 1 {
                        if !first {
                            out.push('*');
                        }
                        first = false;
                        out.push('v');
                        out.push_str(&v.to_string());
                    }
                }
            }
        }
    }
    out.push('\n');
    out
}

fn parse_msolve_bool_gb(text: &str) -> Vec<Anf> {
    let mut body = String::new();
    for line in text.lines() {
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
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
    let mut out = Vec::new();
    for poly_str in trimmed.split(',') {
        let pstr = poly_str.trim();
        if pstr.is_empty() || pstr == "0" {
            continue;
        }
        let mut monos = Vec::new();
        for term in pstr.split('+') {
            let t = term.trim();
            if t.is_empty() || t == "0" {
                continue;
            }
            if t == "1" {
                monos.push(0u64);
                continue;
            }
            let mut m = 0u64;
            for factor in t.split('*') {
                let f = factor.trim();
                if f == "1" || f.is_empty() {
                    continue;
                }
                let var_part = f.split('^').next().unwrap_or(f);
                if let Some(num) = var_part.strip_prefix('v') {
                    let v: usize = num.parse().expect("valid msolve var idx");
                    m |= 1u64 << v;
                }
            }
            monos.push(m);
        }
        monos.sort_unstable();
        let mut dedup = Vec::with_capacity(monos.len());
        let mut i = 0usize;
        while i < monos.len() {
            let cur = monos[i];
            let mut cnt = 1usize;
            while i + cnt < monos.len() && monos[i + cnt] == cur {
                cnt += 1;
            }
            if cnt % 2 == 1 {
                dedup.push(cur);
            }
            i += cnt;
        }
        if !dedup.is_empty() {
            out.push(Anf(dedup));
        }
    }
    out
}

/// Bounded DPLL + unit propagation enumerator for Boolean Groebner bases.
fn enumerate_bool_gb(
    gb: &[Anf],
    nvars: usize,
    outer_vars: usize,
    max_nodes: usize,
) -> (Vec<u64>, bool) {
    let mut solutions = Vec::new();
    let mut nodes = 0usize;
    let mut exhausted = true;
    dpll_gb(
        gb,
        nvars,
        outer_vars,
        0u64,
        0u64,
        &mut solutions,
        &mut nodes,
        max_nodes,
        &mut exhausted,
    );
    (solutions, exhausted)
}

#[allow(clippy::too_many_arguments)]
fn dpll_gb(
    gb: &[Anf],
    nvars: usize,
    outer_vars: usize,
    mut assigned: u64,
    mut values: u64,
    solutions: &mut Vec<u64>,
    nodes: &mut usize,
    max_nodes: usize,
    exhausted: &mut bool,
) {
    if *nodes >= max_nodes {
        *exhausted = false;
        return;
    }
    *nodes += 1;

    let mut reduced: Vec<Vec<u64>> = Vec::with_capacity(gb.len());
    for _ in 0..=nvars {
        reduced.clear();
        let mut changed = false;
        for poly in gb {
            let mut rem = Vec::with_capacity(poly.0.len());
            for &m in &poly.0 {
                if (m & assigned & !values) != 0 {
                    continue;
                }
                rem.push(m & !assigned);
            }
            if rem.is_empty() {
                continue;
            }
            rem.sort_unstable();
            let mut simp = Vec::with_capacity(rem.len());
            let mut i = 0usize;
            while i < rem.len() {
                let cur = rem[i];
                let mut cnt = 1usize;
                while i + cnt < rem.len() && rem[i + cnt] == cur {
                    cnt += 1;
                }
                if cnt % 2 == 1 {
                    simp.push(cur);
                }
                i += cnt;
            }
            if simp.is_empty() {
                continue;
            }
            if simp.len() == 1 && simp[0] == 0 {
                return; // Contradiction 1 = 0
            }
            // Linear unit clause: v = 0 or v + 1 = 0
            if simp.len() == 1 && simp[0].count_ones() == 1 {
                let v = simp[0].trailing_zeros() as usize;
                assigned |= 1u64 << v;
                changed = true;
                continue;
            }
            if simp.len() == 2 && simp[0] == 0 && simp[1].count_ones() == 1 {
                let v = simp[1].trailing_zeros() as usize;
                assigned |= 1u64 << v;
                values |= 1u64 << v;
                changed = true;
                continue;
            }
            reduced.push(simp);
        }
        if !changed {
            break;
        }
    }

    let all_mask = if nvars == 64 {
        u64::MAX
    } else {
        (1u64 << nvars) - 1
    };
    if assigned == all_mask {
        if reduced.is_empty() {
            solutions.push(values);
        }
        return;
    }

    // Choose branching variable: prefer unassigned outer factor-base variables first
    let mut branch_var = None;
    for v in 0..outer_vars {
        if ((assigned >> v) & 1) == 0 {
            branch_var = Some(v);
            break;
        }
    }
    if branch_var.is_none() {
        for v in outer_vars..nvars {
            if ((assigned >> v) & 1) == 0 {
                branch_var = Some(v);
                break;
            }
        }
    }
    let Some(v) = branch_var else { return };
    let bit = 1u64 << v;
    dpll_gb(
        gb,
        nvars,
        outer_vars,
        assigned | bit,
        values,
        solutions,
        nodes,
        max_nodes,
        exhausted,
    );
    dpll_gb(
        gb,
        nvars,
        outer_vars,
        assigned | bit,
        values | bit,
        solutions,
        nodes,
        max_nodes,
        exhausted,
    );
}

pub fn run_msolve_boolean(sys: &BooleanSystem, threads: usize) -> MsolveBoolRun {
    let guard = TempDirGuard::create();
    let in_path = guard.dir.join("in.ms");
    let out_path = guard.dir.join("out.ms");
    fs::write(&in_path, format_boolean_msolve(sys)).expect("write boolean msolve input");

    let t0 = Instant::now();
    let output = Command::new("msolve")
        .arg("-g")
        .arg("2")
        .arg("-v")
        .arg("2")
        .arg("-t")
        .arg(threads.to_string())
        .arg("-f")
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .output()
        .expect("invoke msolve");
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    assert!(
        output.status.success(),
        "msolve boolean failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let mut log = String::from_utf8_lossy(&output.stdout).into_owned();
    log.push('\n');
    log.push_str(&String::from_utf8_lossy(&output.stderr));
    let (
        mut max_f4_degree,
        peak_rows,
        peak_cols,
        peak_f4_cells,
        total_f4_cells,
        f4_rounds,
        peak_density_pct,
    ) = parse_msolve_telemetry(&log);

    let gb_text = fs::read_to_string(&out_path).expect("read msolve output");
    let gb = parse_msolve_bool_gb(&gb_text);
    let unsat = gb.len() == 1 && gb[0].0.len() == 1 && gb[0].0[0] == 0;
    if max_f4_degree == 0 {
        max_f4_degree = sys.polys.iter().map(Anf::degree).max().unwrap_or(0) as u32;
    }

    let planted_residuals_zero = match sys.planted_assign {
        Some(pa) => gb.iter().all(|p| !p.eval(pa)),
        None => true,
    };

    let (sols, gb_exhausted) = if unsat {
        (Vec::new(), true)
    } else {
        enumerate_bool_gb(&gb, sys.nvars, sys.outer_vars, 200_000)
    };
    let mut outer_solutions = BTreeSet::new();
    for s in sols {
        outer_solutions.insert(sys.decode_outer_xs(s));
    }
    let planted_recovered = match sys.planted_assign {
        Some(pa) => {
            let want = sys.decode_outer_xs(pa);
            !unsat && planted_residuals_zero && outer_solutions.contains(&want)
        }
        None => false,
    };

    MsolveBoolRun {
        unsat,
        max_f4_degree,
        peak_rows,
        peak_cols,
        peak_f4_cells,
        total_f4_cells,
        f4_rounds,
        peak_density_pct,
        basis_size: gb.len(),
        wall_ms,
        planted_residuals_zero,
        gb_exhausted,
        outer_solutions,
        planted_recovered,
    }
}

fn parse_msolve_fp_gb(text: &str, p: u64) -> Vec<TriPolyFp> {
    let mut body = String::new();
    for line in text.lines() {
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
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
    let mut out = Vec::new();
    for poly_str in trimmed.split(',') {
        let pstr = poly_str.trim();
        if pstr.is_empty() || pstr == "0" {
            continue;
        }
        // Normalize '-' into '+-' for splitting terms cleanly
        let norm = pstr.replace('-', "+-");
        let mut terms: BTreeMap<(u8, u8, u8), u64> = BTreeMap::new();
        for raw_term in norm.split('+') {
            let t = raw_term.trim();
            if t.is_empty() {
                continue;
            }
            let (neg, unsigned) = if let Some(rest) = t.strip_prefix('-') {
                (true, rest.trim())
            } else {
                (false, t)
            };
            if unsigned.is_empty() {
                continue;
            }
            let mut coeff = 1u64;
            let (mut e1, mut e2, mut e3) = (0u8, 0u8, 0u8);
            for factor in unsigned.split('*') {
                let f = factor.trim();
                if f.is_empty() {
                    continue;
                }
                if let Some(rest) = f.strip_prefix('x') {
                    let mut sp = rest.split('^');
                    let vidx: usize = sp.next().unwrap().parse().expect("var idx");
                    let exp: u8 = sp.next().map(|s| s.parse().expect("exp")).unwrap_or(1);
                    match vidx {
                        1 => e1 += exp,
                        2 => e2 += exp,
                        3 => e3 += exp,
                        _ => panic!("unexpected var x{vidx}"),
                    }
                } else {
                    let c: u64 = f.parse().expect("integer coeff in msolve Fp GB");
                    coeff = mod_mul(coeff, c % p, p);
                }
            }
            let signed_c = if neg && coeff != 0 { p - coeff } else { coeff };
            if signed_c != 0 {
                let cur = terms.get(&(e1, e2, e3)).copied().unwrap_or(0);
                let nv = mod_add(cur, signed_c, p);
                if nv == 0 {
                    terms.remove(&(e1, e2, e3));
                } else {
                    terms.insert((e1, e2, e3), nv);
                }
            }
        }
        if !terms.is_empty() {
            out.push(TriPolyFp { p, terms });
        }
    }
    out
}

pub fn run_msolve_fp_s4(
    p: u64,
    s4: &TriPolyFp,
    mb1: &TriPolyFp,
    mb2: &TriPolyFp,
    mb3: &TriPolyFp,
    fb_xs: &[u64],
) -> MsolveFpRun {
    let guard = TempDirGuard::create();
    let in_path = guard.dir.join("in.ms");
    let out_path = guard.dir.join("out.ms");
    let input = format!(
        "x1, x2, x3\n{p}\n{},\n{},\n{},\n{}\n",
        s4.format_msolve(),
        mb1.format_msolve(),
        mb2.format_msolve(),
        mb3.format_msolve()
    );
    fs::write(&in_path, input).expect("write Fp msolve input");

    let t0 = Instant::now();
    let output = Command::new("msolve")
        .arg("-g")
        .arg("2")
        .arg("-v")
        .arg("2")
        .arg("-t")
        .arg("1")
        .arg("--signature-f4")
        .arg("0")
        .arg("-f")
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .output()
        .expect("invoke msolve Fp");
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    assert!(
        output.status.success(),
        "msolve Fp failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let mut log = String::from_utf8_lossy(&output.stdout).into_owned();
    log.push('\n');
    log.push_str(&String::from_utf8_lossy(&output.stderr));
    let (
        max_f4_degree,
        peak_rows,
        peak_cols,
        peak_f4_cells,
        total_f4_cells,
        f4_rounds,
        peak_density_pct,
    ) = parse_msolve_telemetry(&log);

    let gb_text = fs::read_to_string(&out_path).expect("read Fp msolve output");
    let gb = parse_msolve_fp_gb(&gb_text, p);
    let unsat = gb.len() == 1
        && gb[0].terms.len() == 1
        && gb[0].terms.contains_key(&(0, 0, 0));

    // Exact exhaustive evaluation of GB over all |B|^3 points in B^3
    let mut gb_solutions_in_b3 = BTreeSet::new();
    if !unsat {
        // Precompute powers x^e mod p for x in fb_xs (fast!)
        let max_e = gb
            .iter()
            .flat_map(|g| g.terms.keys().flat_map(|&(a, b, c)| [a, b, c]))
            .max()
            .unwrap_or(0) as usize;
        let pows: Vec<Vec<u64>> = fb_xs
            .iter()
            .map(|&x| (0..=max_e).map(|e| mod_pow(x, e as u64, p)).collect())
            .collect();
        for (i1, &x1) in fb_xs.iter().enumerate() {
            for (i2, &x2) in fb_xs.iter().enumerate() {
                for (i3, &x3) in fb_xs.iter().enumerate() {
                    let mut ok = true;
                    for g in &gb {
                        let mut acc = 0u64;
                        for (&(e1, e2, e3), &c) in &g.terms {
                            let t = mod_mul(
                                c,
                                mod_mul(
                                    pows[i1][e1 as usize],
                                    mod_mul(pows[i2][e2 as usize], pows[i3][e3 as usize], p),
                                    p,
                                ),
                                p,
                            );
                            acc = mod_add(acc, t, p);
                        }
                        if acc != 0 {
                            ok = false;
                            break;
                        }
                    }
                    if ok {
                        gb_solutions_in_b3.insert([x1, x2, x3]);
                    }
                }
            }
        }
    }

    MsolveFpRun {
        unsat,
        max_f4_degree,
        peak_rows,
        peak_cols,
        peak_f4_cells,
        total_f4_cells,
        f4_rounds,
        peak_density_pct,
        basis_size: gb.len(),
        wall_ms,
        gb_solutions_in_b3,
    }
}
