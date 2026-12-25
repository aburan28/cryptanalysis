#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use crate::{
    mpoly_eval, poly_gcd, poly_roots_fp, poly_trim, Fp, MultiPoly3, OpCounter,
};

static MSOLVE_TMP_SEQ: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Debug)]
pub struct MsolveRunResult {
    pub witnesses_raw: Vec<Vec<u64>>,
    pub wall_us: u64,
    pub child_rss_kb: u64,
    pub first_gb_max_cols: u64,
    pub first_gb_max_rows: u64,
    pub d_wall: u64,
    pub est_f4_ops: u64,
}

pub fn find_msolve_bin() -> PathBuf {
    if let Ok(home) = env::var("HOME") {
        let local = PathBuf::from(home).join(".local/bin/msolve");
        if local.is_file() {
            return local;
        }
    }
    PathBuf::from("msolve")
}

/// Format a sparse `MultiPoly3` in `nvars` variables (`vnames`) for `msolve`.
pub fn format_mpoly_msolve(poly: &MultiPoly3, vnames: &[&str]) -> String {
    if poly.is_empty() {
        return "0".to_string();
    }
    let mut terms = Vec::with_capacity(poly.len());
    for (&mon, &c) in poly {
        if c == 0 {
            continue;
        }
        let mut factors = vec![c.to_string()];
        for (idx, &vname) in vnames.iter().enumerate() {
            let e = mon[idx];
            if e == 1 {
                factors.push(vname.to_string());
            } else if e > 1 {
                factors.push(format!("{vname}^{e}"));
            }
        }
        terms.push(factors.join("*"));
    }
    if terms.is_empty() {
        "0".to_string()
    } else {
        terms.join(" + ")
    }
}

/// Format a univariate polynomial `coeffs` in variable `vname` for `msolve`.
pub fn format_upoly_msolve(coeffs: &[u64], vname: &str) -> String {
    let mut terms = Vec::new();
    for (i, &c) in coeffs.iter().enumerate() {
        if c == 0 {
            continue;
        }
        if i == 0 {
            terms.push(c.to_string());
        } else if i == 1 {
            terms.push(format!("{c}*{vname}"));
        } else {
            terms.push(format!("{c}*{vname}^{i}"));
        }
    }
    if terms.is_empty() {
        "0".to_string()
    } else {
        terms.join(" + ")
    }
}

/// Run pinned `msolve 0.11.0 -v 2 -t 1` wrapped in `/usr/bin/time -v` (when available)
/// to measure wall time, child peak RSS, first-GB max columns, and `D_wall`,
/// and parse all `F_p`-rational roots directly from `msolve`'s output file.
pub fn run_msolve_system(
    fp: Fp,
    vnames: &[&str],
    eq_strings: &[String],
    verify_polys: &[MultiPoly3],
) -> MsolveRunResult {
    let seq = MSOLVE_TMP_SEQ.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let dir = env::temp_dir().join(format!("dixon_bezout_ms_{pid}_{seq}"));
    fs::create_dir_all(&dir).expect("create temp dir for msolve");
    let in_path = dir.join("in.ms");
    let out_path = dir.join("out.ms");

    let mut content = String::new();
    content.push_str(&vnames.join(", "));
    content.push('\n');
    content.push_str(&fp.p.to_string());
    content.push('\n');
    content.push_str(&eq_strings.join(",\n"));
    content.push('\n');
    fs::write(&in_path, content).expect("write msolve input");

    let msolve_bin = find_msolve_bin();
    let use_gnu_time = PathBuf::from("/usr/bin/time").is_file();

    let t0 = Instant::now();
    let output = if use_gnu_time {
        Command::new("/usr/bin/time")
            .arg("-v")
            .arg(&msolve_bin)
            .args(["-v", "2", "-t", "1", "-f"])
            .arg(&in_path)
            .arg("-o")
            .arg(&out_path)
            .output()
            .expect("spawn /usr/bin/time msolve")
    } else {
        Command::new(&msolve_bin)
            .args(["-v", "2", "-t", "1", "-f"])
            .arg(&in_path)
            .arg("-o")
            .arg(&out_path)
            .output()
            .expect("spawn msolve")
    };
    let wall_us = t0.elapsed().as_micros() as u64;
    assert!(
        output.status.success(),
        "msolve failed: stderr={}",
        String::from_utf8_lossy(&output.stderr)
    );

    let stderr = String::from_utf8_lossy(&output.stderr);
    let out_txt = fs::read_to_string(&out_path).expect("read msolve output");
    let _ = fs::remove_dir_all(&dir);

    let (d_wall, first_gb_max_rows, first_gb_max_cols, est_f4_ops, child_rss_kb) =
        parse_msolve_stderr(&stderr);

    let witnesses_raw = parse_msolve_output(&out_txt, fp, vnames, verify_polys);

    MsolveRunResult {
        witnesses_raw,
        wall_us,
        child_rss_kb,
        first_gb_max_cols,
        first_gb_max_rows,
        d_wall,
        est_f4_ops,
    }
}

fn parse_msolve_stderr(stderr: &str) -> (u64, u64, u64, u64, u64) {
    let mut in_first_gb = false;
    let mut finished_first_gb = false;
    let mut d_wall = 0u64;
    let mut max_rows = 0u64;
    let mut max_cols = 0u64;
    let mut est_f4_ops = 0u64;
    let mut rss_kb = 0u64;

    for raw_line in stderr.lines() {
        let line = raw_line.trim();
        if let Some(rest) = line.strip_prefix("Maximum resident set size (kbytes):") {
            if let Ok(v) = rest.trim().parse::<u64>() {
                rss_kb = v;
            }
            continue;
        }
        if line.starts_with("deg") && line.contains("sel") && line.contains("pairs") {
            if !finished_first_gb {
                in_first_gb = true;
            }
            continue;
        }
        if in_first_gb && line.starts_with("reduce final basis") {
            in_first_gb = false;
            finished_first_gb = true;
            continue;
        }
        if in_first_gb {
            // F4 round row: `<deg> <sel> <pairs> <rows> x <cols> <density>% ...`
            let toks: Vec<&str> = line.split_whitespace().collect();
            if toks.len() >= 6 && toks[4] == "x" {
                if let (Ok(deg), Ok(r), Ok(c)) = (
                    toks[0].parse::<u64>(),
                    toks[3].parse::<u64>(),
                    toks[5].parse::<u64>(),
                ) {
                    d_wall = d_wall.max(deg);
                    max_rows = max_rows.max(r);
                    max_cols = max_cols.max(c);
                    // Sparse F4 linear algebra lower bound: rows * cols (plus pivot ops)
                    let density_pct = toks
                        .get(6)
                        .and_then(|s| s.trim_end_matches('%').parse::<f64>().ok())
                        .unwrap_or(20.0);
                    let nnz = ((r as f64) * (c as f64) * (density_pct / 100.0)).ceil() as u64;
                    // Row reduction touches roughly r * nnz / 2 or min(r,c) * nnz
                    est_f4_ops += nnz.saturating_mul(r.min(c).max(1));
                }
            }
        }
        if max_cols == 0 && line.starts_with("max. matrix data") {
            let toks: Vec<&str> = line.split_whitespace().collect();
            // max. matrix data <rows> x <cols> (...)
            if toks.len() >= 6 && toks[4] == "x" {
                if let (Ok(r), Ok(c)) = (toks[3].parse::<u64>(), toks[5].parse::<u64>()) {
                    max_rows = max_rows.max(r);
                    max_cols = max_cols.max(c);
                }
            }
        }
    }
    (d_wall, max_rows, max_cols, est_f4_ops.max(max_rows * max_cols), rss_kb)
}

#[derive(Clone, Debug)]
enum Nested {
    Str(String),
    List(Vec<Nested>),
}

fn parse_nested_brackets(s: &str) -> Option<Nested> {
    let trimmed = s.trim().trim_end_matches(':').trim();
    let bytes = trimmed.as_bytes();
    let mut pos = 0usize;
    parse_node(bytes, &mut pos)
}

fn skip_ws(b: &[u8], pos: &mut usize) {
    while *pos < b.len() && b[*pos].is_ascii_whitespace() {
        *pos += 1;
    }
}

fn parse_node(b: &[u8], pos: &mut usize) -> Option<Nested> {
    skip_ws(b, pos);
    if *pos >= b.len() {
        return None;
    }
    if b[*pos] == b'[' {
        *pos += 1;
        let mut items = Vec::new();
        loop {
            skip_ws(b, pos);
            if *pos >= b.len() {
                break;
            }
            if b[*pos] == b']' {
                *pos += 1;
                break;
            }
            let item = parse_node(b, pos)?;
            items.push(item);
            skip_ws(b, pos);
            if *pos < b.len() && b[*pos] == b',' {
                *pos += 1;
            }
        }
        Some(Nested::List(items))
    } else {
        let start = *pos;
        let mut in_quote = false;
        while *pos < b.len() {
            let ch = b[*pos];
            if ch == b'\'' {
                in_quote = !in_quote;
                *pos += 1;
            } else if !in_quote && (ch == b',' || ch == b']') {
                break;
            } else {
                *pos += 1;
            }
        }
        let token = String::from_utf8_lossy(&b[start..*pos]).trim().to_string();
        Some(Nested::Str(token))
    }
}

fn nested_to_u64_vec(node: &Nested, fp: Fp) -> Option<Vec<u64>> {
    let Nested::List(items) = node else {
        return None;
    };
    let mut out = Vec::with_capacity(items.len());
    for it in items {
        let Nested::Str(s) = it else {
            return None;
        };
        let v: i128 = s.trim().parse().ok()?;
        out.push(fp.norm(v));
    }
    Some(out)
}

fn eval_horner(coeffs: &[u64], x: u64, fp: Fp) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = fp.add(fp.mul(acc, x), c);
    }
    acc
}

fn parse_msolve_output(
    out_txt: &str,
    fp: Fp,
    vnames: &[&str],
    verify_polys: &[MultiPoly3],
) -> Vec<Vec<u64>> {
    let Some(root) = parse_nested_brackets(out_txt) else {
        return Vec::new();
    };
    let Nested::List(top) = root else {
        return Vec::new();
    };
    if top.is_empty() {
        return Vec::new();
    }
    if let Nested::Str(code) = &top[0] {
        if code.trim() == "-1" {
            return Vec::new();
        }
    }
    if top.len() < 2 {
        return Vec::new();
    }
    let Nested::List(body) = &top[1] else {
        return Vec::new();
    };
    // body = [p, nvars_msolve, deg_ideal, vars_list, lin_form, payload]
    if body.len() < 6 {
        return Vec::new();
    }
    let Nested::List(payload) = &body[5] else {
        return Vec::new();
    };
    if payload.is_empty() {
        return Vec::new();
    }
    let k = vnames.len();
    let mut dummy_ops = OpCounter::default();

    let msolve_vars: Vec<String> = match &body[3] {
        Nested::List(vs) => vs
            .iter()
            .filter_map(|n| match n {
                Nested::Str(s) => Some(s.trim().trim_matches('\'').to_string()),
                _ => None,
            })
            .collect(),
        _ => vnames.iter().map(|s| (*s).to_string()).collect(),
    };
    let m_total = msolve_vars.len();
    let var_perm: Vec<usize> = vnames
        .iter()
        .map(|vn| {
            msolve_vars
                .iter()
                .position(|mv| mv == vn)
                .unwrap_or_else(|| panic!("variable {vn} missing from msolve output vars {msolve_vars:?}"))
        })
        .collect();

    // Check RUR format (p >= 2^15): payload = [1, [[deg_w, [w_coeffs]], [deg_d, [d_coeffs]], [param_1, ...]]]
    if payload.len() == 2 {
        if let (Nested::Str(tag), Nested::List(rur_list)) = (&payload[0], &payload[1]) {
            if tag.trim() == "1" && rur_list.len() >= 3 {
                if let (
                    Nested::List(w_pair),
                    Nested::List(d_pair),
                    Nested::List(params),
                ) = (&rur_list[0], &rur_list[1], &rur_list[2])
                {
                    if w_pair.len() >= 2 && d_pair.len() >= 2 {
                        let w_coeffs = nested_to_u64_vec(&w_pair[1], fp).unwrap_or_default();
                        let d_coeffs = nested_to_u64_vec(&d_pair[1], fp).unwrap_or_default();
                        let mut p_polys = Vec::with_capacity(params.len());
                        for param_node in params {
                            if let Nested::List(inner) = param_node {
                                if let Some(Nested::List(deg_and_c)) = inner.first() {
                                    if deg_and_c.len() >= 2 {
                                        let mut pc =
                                            nested_to_u64_vec(&deg_and_c[1], fp).unwrap_or_default();
                                        if inner.len() >= 2 {
                                            if let Nested::Str(sc_s) = &inner[1] {
                                                if let Ok(sc) = sc_s.trim().parse::<i128>() {
                                                    let sc_u = fp.norm(sc);
                                                    if sc_u != 0 && sc_u != 1 {
                                                        let inv_sc = fp.inv(sc_u);
                                                        for c in &mut pc {
                                                            *c = fp.mul(*c, inv_sc);
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                        p_polys.push(pc);
                                    }
                                }
                            }
                        }
                        let t_roots = poly_roots_fp(&w_coeffs, fp, &mut dummy_ops);
                        let mut sols = Vec::new();
                        for t in t_roots {
                            let den = eval_horner(&d_coeffs, t, fp);
                            if den == 0 {
                                continue;
                            }
                            let inv_den = fp.inv(den);
                            let mut ms_vals = Vec::with_capacity(m_total);
                            for pc in &p_polys {
                                let num = fp.neg(eval_horner(pc, t, fp));
                                ms_vals.push(fp.mul(num, inv_den));
                            }
                            // In msolve RUR, the last variable in `msolve_vars` is parameterized by `t` itself.
                            if ms_vals.len() + 1 == m_total {
                                ms_vals.push(t);
                            }
                            if ms_vals.len() == m_total {
                                let pt: Vec<u64> = var_perm.iter().map(|&idx| ms_vals[idx]).collect();
                                if pt.len() == k
                                    && verify_polys.iter().all(|vp| mpoly_eval(vp, &pt, fp) == 0)
                                {
                                    sols.push(pt);
                                }
                            }
                        }
                        sols.sort();
                        sols.dedup();
                        return sols;
                    }
                }
            }
        }
    }

    // Lex Groebner basis format (p < 2^15, e.g. p in {101, 1009}):
    // payload = [poly_str_1, poly_str_2, ...] in `msolve_vars` (body[3]).
    let mut lex_polys: Vec<Vec<(Vec<u8>, u64)>> = Vec::new();
    for node in payload {
        if let Nested::Str(pstr) = node {
            lex_polys.push(parse_msolve_poly_expr(pstr, &msolve_vars, fp));
        }
    }
    let mut partial = vec![0u64; m_total];
    let mut all_sols = Vec::new();
    solve_lex_rec(
        m_total,
        m_total - 1,
        &lex_polys,
        &mut partial,
        fp,
        &mut dummy_ops,
        &var_perm,
        verify_polys,
        &mut all_sols,
    );
    all_sols.sort();
    all_sols.dedup();
    all_sols
}

fn parse_msolve_poly_expr(expr: &str, vars: &[String], fp: Fp) -> Vec<(Vec<u8>, u64)> {
    let mut map: std::collections::BTreeMap<Vec<u8>, u64> = std::collections::BTreeMap::new();
    // Normalize `-` into `+-` for splitting terms
    let mut norm = String::with_capacity(expr.len() + 16);
    for (idx, ch) in expr.chars().enumerate() {
        if ch == '-' && idx > 0 {
            norm.push('+');
        }
        if !ch.is_whitespace() {
            norm.push(ch);
        }
    }
    for term in norm.split('+') {
        if term.is_empty() {
            continue;
        }
        let mut coeff = 1u64;
        let mut exps = vec![0u8; vars.len()];
        for fac in term.split('*') {
            if fac.is_empty() {
                continue;
            }
            if let Ok(c_int) = fac.parse::<i128>() {
                coeff = fp.mul(coeff, fp.norm(c_int));
            } else {
                let (vpart, epart) = match fac.split_once('^') {
                    Some((v, e)) => (v, e.parse::<u8>().unwrap_or(1)),
                    None => (fac, 1u8),
                };
                if let Some(vidx) = vars.iter().position(|v| v == vpart) {
                    exps[vidx] = exps[vidx].saturating_add(epart);
                }
            }
        }
        if coeff != 0 {
            let cur = map.get(&exps).copied().unwrap_or(0);
            let nxt = fp.add(cur, coeff);
            if nxt == 0 {
                map.remove(&exps);
            } else {
                map.insert(exps, nxt);
            }
        }
    }
    map.into_iter().collect()
}

#[allow(clippy::too_many_arguments)]
fn solve_lex_rec(
    m_total: usize,
    var_idx: usize,
    polys: &[Vec<(Vec<u8>, u64)>],
    partial: &mut [u64],
    fp: Fp,
    ops: &mut OpCounter,
    var_perm: &[usize],
    verify_polys: &[MultiPoly3],
    out: &mut Vec<Vec<u64>>,
) {
    // Collect all polynomials whose active unassigned variables are subset of {var_idx}
    // (i.e. all variables < var_idx have exponent 0).
    let mut g_uni: Vec<u64> = Vec::new();
    for p in polys {
        if p.iter().any(|(exps, _)| exps[..var_idx].iter().any(|&e| e > 0)) {
            continue;
        }
        // Specialize variables > var_idx using `partial`
        let max_deg = p.iter().map(|(exps, _)| exps[var_idx] as usize).max().unwrap_or(0);
        let mut u = vec![0u64; max_deg + 1];
        for (exps, c) in p {
            let mut val = *c;
            for j in (var_idx + 1)..m_total {
                let ej = exps[j];
                if ej > 0 {
                    val = fp.mul(val, fp.pow(partial[j], ej as u64));
                }
            }
            let d = exps[var_idx] as usize;
            u[d] = fp.add(u[d], val);
        }
        poly_trim(&mut u);
        if u.is_empty() {
            continue;
        }
        if u.len() == 1 {
            // Nonzero constant -> inconsistent branch!
            return;
        }
        g_uni = if g_uni.is_empty() {
            u
        } else {
            poly_gcd(&g_uni, &u, fp, ops)
        };
        if g_uni.len() == 1 {
            return;
        }
    }
    if g_uni.is_empty() {
        return;
    }
    let roots = poly_roots_fp(&g_uni, fp, ops);
    for r in roots {
        partial[var_idx] = r;
        if var_idx == 0 {
            let cand: Vec<u64> = var_perm.iter().map(|&idx| partial[idx]).collect();
            if verify_polys.iter().all(|vp| mpoly_eval(vp, &cand, fp) == 0) {
                out.push(cand);
            }
        } else {
            solve_lex_rec(
                m_total,
                var_idx - 1,
                polys,
                partial,
                fp,
                ops,
                var_perm,
                verify_polys,
                out,
            );
        }
    }
}
