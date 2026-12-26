#![forbid(unsafe_code)]

//! Panel 1 (IDEA-111): Radical Montgomery-Ladder Branch Ideals solved via msolve 0.11.0 F4
//! vs matched cycle-free W=16 Pollard kangaroo/rho on the identical b-bit scalar window.

use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::thread;
use std::time::{Duration, Instant};

use crate::curves::{generate_montgomery_prime_subgroup_curve, MontgomeryCurve, Point};
use crate::field::{mod_add, mod_mul, mod_neg, mod_sub, Rng};
use crate::stats::{ols_fit, OlsFit};

static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);

/// Sparse multivariate polynomial over F_p.
/// Monomial key: sorted list of (var_idx, exponent) with exponent > 0.
#[derive(Clone, Debug)]
pub struct MPolyFp {
    pub p: u64,
    pub terms: BTreeMap<Vec<(usize, u32)>, u64>,
}

impl MPolyFp {
    pub fn zero(p: u64) -> Self {
        Self {
            p,
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let mut poly = Self::zero(p);
        let r = c % p;
        if r != 0 {
            poly.terms.insert(Vec::new(), r);
        }
        poly
    }

    pub fn var(idx: usize, p: u64) -> Self {
        let mut poly = Self::zero(p);
        poly.terms.insert(vec![(idx, 1)], 1);
        poly
    }

    pub fn add(&self, other: &Self) -> Self {
        let p = self.p;
        let mut out = self.terms.clone();
        for (m, &c) in &other.terms {
            let entry = out.entry(m.clone()).or_insert(0);
            *entry = mod_add(*entry, c, p);
            if *entry == 0 {
                out.remove(m);
            }
        }
        Self { p, terms: out }
    }

    pub fn sub(&self, other: &Self) -> Self {
        let p = self.p;
        let mut out = self.terms.clone();
        for (m, &c) in &other.terms {
            let entry = out.entry(m.clone()).or_insert(0);
            *entry = mod_sub(*entry, c, p);
            if *entry == 0 {
                out.remove(m);
            }
        }
        Self { p, terms: out }
    }

    pub fn mul(&self, other: &Self) -> Self {
        let p = self.p;
        let mut out: BTreeMap<Vec<(usize, u32)>, u64> = BTreeMap::new();
        for (m1, &c1) in &self.terms {
            for (m2, &c2) in &other.terms {
                let prod_c = mod_mul(c1, c2, p);
                if prod_c == 0 {
                    continue;
                }
                let m = merge_monomials(m1, m2);
                let entry = out.entry(m.clone()).or_insert(0);
                *entry = mod_add(*entry, prod_c, p);
                if *entry == 0 {
                    out.remove(&m);
                }
            }
        }
        Self { p, terms: out }
    }

    pub fn to_msolve_string(&self, names: &[String]) -> String {
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for (m, &c) in &self.terms {
            if m.is_empty() {
                parts.push(c.to_string());
            } else {
                let mon = m
                    .iter()
                    .map(|&(v, e)| {
                        if e == 1 {
                            names[v].clone()
                        } else {
                            format!("{}^{}", names[v], e)
                        }
                    })
                    .collect::<Vec<_>>()
                    .join("*");
                if c == 1 {
                    parts.push(mon);
                } else {
                    parts.push(format!("{}*{}", c, mon));
                }
            }
        }
        parts.join(" + ")
    }
}

fn merge_monomials(a: &[(usize, u32)], b: &[(usize, u32)]) -> Vec<(usize, u32)> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0usize, 0usize);
    while i < a.len() && j < b.len() {
        if a[i].0 < b[j].0 {
            out.push(a[i]);
            i += 1;
        } else if b[j].0 < a[i].0 {
            out.push(b[j]);
            j += 1;
        } else {
            out.push((a[i].0, a[i].1 + b[j].1));
            i += 1;
            j += 1;
        }
    }
    out.extend_from_slice(&a[i..]);
    out.extend_from_slice(&b[j..]);
    out
}

#[derive(Clone, Debug)]
pub struct LadderSystem {
    pub p: u64,
    pub b: usize,
    pub var_names: Vec<String>,
    pub polys: Vec<MPolyFp>,
    pub fixed_prefix_bits: Vec<(usize, u64)>,
}

/// Build the exact affine x-only radical Montgomery-ladder branch ideal for
/// `[2^b + delta]P = Q` over F_p.
/// If `fixed_prefix` is non-empty, `fixed_prefix[i]` fixes bit `c_{i+1}` (1-indexed MSB-first).
pub fn build_ladder_system(
    curve: &MontgomeryCurve,
    x_p: u64,
    x_q: u64,
    b: usize,
    fixed_prefix: &[(usize, u64)],
) -> LadderSystem {
    let p = curve.p;
    let x_2p = curve.x_dbl(x_p).expect("2P must be affine");
    let mut var_names = Vec::new();
    let mut add_var = |name: String| -> MPolyFp {
        let idx = var_names.len();
        var_names.push(name);
        MPolyFp::var(idx, p)
    };

    let mut u_vars = Vec::with_capacity(b);
    let mut v_vars = Vec::with_capacity(b);
    u_vars.push(MPolyFp::constant(x_p, p));
    v_vars.push(MPolyFp::constant(x_2p, p));
    for j in 1..b {
        u_vars.push(add_var(format!("u{}", j)));
        v_vars.push(add_var(format!("v{}", j)));
    }
    let mut c_vars = Vec::with_capacity(b);
    for j in 1..=b {
        c_vars.push(add_var(format!("c{}", j)));
    }

    let one = MPolyFp::constant(1, p);
    let four = MPolyFp::constant(4, p);
    let pa = MPolyFp::constant(curve.a, p);
    let px_p = MPolyFp::constant(x_p, p);
    let px_q = MPolyFp::constant(x_q, p);

    let mut fixed_map: HashMap<usize, u64> = HashMap::new();
    for &(bit_idx_1based, val) in fixed_prefix {
        fixed_map.insert(bit_idx_1based, val);
    }

    let mut polys = Vec::with_capacity(3 * b);
    for (idx0, c) in c_vars.iter().enumerate() {
        let j = idx0 + 1;
        if let Some(&val) = fixed_map.get(&j) {
            polys.push(c.sub(&MPolyFp::constant(val, p)));
        } else {
            polys.push(c.mul(c).sub(c));
        }
    }

    for j in 1..b {
        let u = &u_vars[j - 1];
        let v = &v_vars[j - 1];
        let un = &u_vars[j];
        let vn = &v_vars[j];
        let c = &c_vars[j - 1];
        let omc = one.sub(c);

        let u2 = u.mul(u);
        let u2m1 = u2.sub(&one);
        let dbl_u = four
            .mul(u)
            .mul(&u2.add(&pa.mul(u)).add(&one))
            .mul(un)
            .sub(&u2m1.mul(&u2m1));

        let v2 = v.mul(v);
        let v2m1 = v2.sub(&one);
        let dbl_v = four
            .mul(v)
            .mul(&v2.add(&pa.mul(v)).add(&one))
            .mul(vn)
            .sub(&v2m1.mul(&v2m1));

        polys.push(omc.mul(&dbl_u).add(&c.mul(&dbl_v)));

        let diff = u.sub(v);
        let uv1 = u.mul(v).sub(&one);
        let sum_target = omc.mul(vn).add(&c.mul(un));
        polys.push(
            px_p.mul(&diff)
                .mul(&diff)
                .mul(&sum_target)
                .sub(&uv1.mul(&uv1)),
        );
    }

    // Final step j = b: u_b = x_Q
    let u = &u_vars[b - 1];
    let v = &v_vars[b - 1];
    let c = &c_vars[b - 1];
    let omc = one.sub(c);

    let u2 = u.mul(u);
    let u2m1 = u2.sub(&one);
    let dbl_u = four
        .mul(u)
        .mul(&u2.add(&pa.mul(u)).add(&one))
        .mul(&px_q)
        .sub(&u2m1.mul(&u2m1));

    let diff = u.sub(v);
    let uv1 = u.mul(v).sub(&one);
    let add_uv = px_p
        .mul(&diff)
        .mul(&diff)
        .mul(&px_q)
        .sub(&uv1.mul(&uv1));

    polys.push(omc.mul(&dbl_u).add(&c.mul(&add_uv)));

    LadderSystem {
        p,
        b,
        var_names,
        polys,
        fixed_prefix_bits: fixed_prefix.to_vec(),
    }
}

#[derive(Clone, Debug)]
pub struct MsolveRunResult {
    pub b: usize,
    pub p: u64,
    pub curve_a: u64,
    pub n_vars: usize,
    pub n_polys: usize,
    pub delta_true: u64,
    pub delta_recovered: Option<u64>,
    pub exact_match: bool,
    pub censored: bool,
    pub ideal_degree: Option<u64>,
    pub d_f4: u64,
    pub rows_reduced: u64,
    pub pairs_reduced: u64,
    pub max_mat_rows: u64,
    pub max_mat_cols: u64,
    pub max_mat_cells: u64,
    pub wall_ms: f64,
}

pub fn solve_ladder_msolve(
    curve: &MontgomeryCurve,
    p_pt: Point,
    b: usize,
    delta: u64,
    fixed_prefix: &[(usize, u64)],
    timeout_s: u64,
) -> MsolveRunResult {
    let Point::Affine(x_p, _) = p_pt else {
        panic!("base point must be affine");
    };
    let k_true = (1u64 << b) + delta;
    let q_pt = curve.mul(k_true, p_pt);
    let Point::Affine(x_q, _) = q_pt else {
        panic!("target Q must be affine");
    };
    let sys = build_ladder_system(curve, x_p, x_q, b, fixed_prefix);

    let uid = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let in_path = PathBuf::from(format!("/tmp/plps_ladder_{}_{}.ms", pid, uid));
    let out_path = PathBuf::from(format!("/tmp/plps_ladder_{}_{}.out", pid, uid));

    let mut content = String::new();
    content.push_str(&sys.var_names.join(", "));
    content.push('\n');
    content.push_str(&sys.p.to_string());
    content.push('\n');
    for (idx, poly) in sys.polys.iter().enumerate() {
        content.push_str(&poly.to_msolve_string(&sys.var_names));
        if idx + 1 < sys.polys.len() {
            content.push_str(",\n");
        } else {
            content.push('\n');
        }
    }
    fs::write(&in_path, &content).expect("write msolve input");

    let start = Instant::now();
    let mut child = Command::new("msolve")
        .arg("-v")
        .arg("2")
        .arg("-t")
        .arg("1")
        .arg("-f")
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("failed to spawn msolve");

    let timeout = Duration::from_secs(timeout_s);
    let mut censored = false;
    loop {
        if let Some(_status) = child.try_wait().expect("try_wait msolve") {
            break;
        }
        if start.elapsed() >= timeout {
            let _ = child.kill();
            let _ = child.wait();
            censored = true;
            break;
        }
        thread::sleep(Duration::from_millis(5));
    }

    let wall_ms = start.elapsed().as_secs_f64() * 1000.0;
    let output = child.wait_with_output().expect("collect msolve output");
    let log_text = format!(
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    let out_text = fs::read_to_string(&out_path).unwrap_or_default();
    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);

    if censored || !output.status.success() {
        return MsolveRunResult {
            b,
            p: curve.p,
            curve_a: curve.a,
            n_vars: sys.var_names.len(),
            n_polys: sys.polys.len(),
            delta_true: delta,
            delta_recovered: None,
            exact_match: false,
            censored,
            ideal_degree: None,
            d_f4: 0,
            rows_reduced: 0,
            pairs_reduced: 0,
            max_mat_rows: 0,
            max_mat_cols: 0,
            max_mat_cells: 0,
            wall_ms,
        };
    }

    let (d_f4, rows_reduced, pairs_reduced, max_mat_rows, max_mat_cols, ideal_degree) =
        parse_msolve_log(&log_text);
    let delta_recovered = parse_msolve_bits(&out_text, b, sys.var_names.len(), curve.p);
    let exact_match = if let Some(d_rec) = delta_recovered {
        let k_rec = (1u64 << b) + d_rec;
        let q_rec = curve.mul(k_rec, p_pt);
        d_rec == delta && q_rec == q_pt
    } else {
        false
    };

    MsolveRunResult {
        b,
        p: curve.p,
        curve_a: curve.a,
        n_vars: sys.var_names.len(),
        n_polys: sys.polys.len(),
        delta_true: delta,
        delta_recovered,
        exact_match,
        censored: false,
        ideal_degree,
        d_f4,
        rows_reduced,
        pairs_reduced,
        max_mat_rows,
        max_mat_cols,
        max_mat_cells: max_mat_rows.saturating_mul(max_mat_cols),
        wall_ms,
    }
}

fn parse_msolve_log(log: &str) -> (u64, u64, u64, u64, u64, Option<u64>) {
    let mut d_f4 = 0u64;
    let mut rows_reduced = 0u64;
    let mut pairs_reduced = 0u64;
    let mut max_rows = 0u64;
    let mut max_cols = 0u64;
    let mut ideal_deg = None;

    for line in log.lines() {
        let s = line.trim();
        let toks: Vec<&str> = s.split_whitespace().collect();
        if toks.len() >= 6 && toks[0].chars().all(|c| c.is_ascii_digit()) && toks[4] == "x" {
            if let Ok(deg) = toks[0].parse::<u64>() {
                d_f4 = d_f4.max(deg);
            }
        }
        if let Some(rest) = s.strip_prefix("#rows reduced") {
            if let Ok(v) = rest.trim().parse::<u64>() {
                rows_reduced = v;
            }
        } else if let Some(rest) = s.strip_prefix("#pairs reduced") {
            if let Ok(v) = rest.trim().parse::<u64>() {
                pairs_reduced = v;
            }
        } else if let Some(rest) = s.strip_prefix("max. matrix data") {
            let parts: Vec<&str> = rest.split_whitespace().collect();
            if parts.len() >= 3 && parts[1] == "x" {
                if let (Ok(r), Ok(c)) = (parts[0].parse::<u64>(), parts[2].parse::<u64>()) {
                    max_rows = r;
                    max_cols = c;
                }
            }
        } else if let Some(rest) = s.strip_prefix("degree of ideal") {
            if let Ok(v) = rest.trim().parse::<u64>() {
                ideal_deg = Some(v);
            }
        }
    }
    (
        d_f4,
        rows_reduced,
        pairs_reduced,
        max_rows,
        max_cols,
        ideal_deg,
    )
}

/// Parse exact bit assignments `c1..cb` from either msolve's linear Gröbner basis format
/// (used for p < 2^15) or its Rational Univariate Representation (RUR, used for p > 2^15).
fn parse_msolve_bits(out: &str, b: usize, n_vars: usize, p: u64) -> Option<u64> {
    // 1. Try linear Gröbner basis format (`1*c{j}^1` or `1*c{j}^1+<const>`)
    let mut bits: Vec<Option<u64>> = vec![None; b];
    for raw_line in out.lines() {
        let cleaned = raw_line
            .trim()
            .trim_start_matches('[')
            .trim_end_matches([',', ']', ':'])
            .trim();
        for j in 1..=b {
            let prefix = format!("1*c{}^1", j);
            if let Some(rest) = cleaned.strip_prefix(&prefix) {
                if rest.is_empty() {
                    bits[j - 1] = Some(0);
                } else if let Some(num_str) = rest.strip_prefix('+') {
                    if let Ok(c_val) = num_str.parse::<u64>() {
                        let root = mod_neg(c_val, p);
                        if root <= 1 {
                            bits[j - 1] = Some(root);
                        }
                    }
                } else if let Some(num_str) = rest.strip_prefix('-') {
                    if let Ok(c_val) = num_str.parse::<u64>() {
                        let root = c_val % p;
                        if root <= 1 {
                            bits[j - 1] = Some(root);
                        }
                    }
                }
            }
        }
    }
    if bits.iter().all(|x| x.is_some()) {
        let mut delta = 0u64;
        for bit_opt in bits {
            delta = (delta << 1) | bit_opt?;
        }
        return Some(delta);
    }

    // 2. Try RUR format for degree-1 ideal:
    //    [..., [1, [[1, [a_last, 1]], [0, [1]], [ [[deg, [a_0]]], ..., [[deg, [a_{n_vars-2}]]] ]]]]
    let compact: String = out.chars().filter(|c| !c.is_whitespace()).collect();
    let rur_start = compact.find("[1,[[1,[")?;
    let rest = &compact[rur_start + "[1,[[1,[".len()..];
    let comma_pos = rest.find(',')?;
    let a_last = rest[..comma_pos].parse::<u64>().ok()?;
    let c_last = mod_neg(a_last, p);
    if c_last > 1 {
        return None;
    }
    // Locate the parametrization array after `[0,[1]],[`
    let param_marker = "[0,[1]],[";
    let p_start = rest.find(param_marker)? + param_marker.len();
    let p_slice = &rest[p_start..];
    // Extract all `[[0,[val]]]` or `[[-1,[0]]]` entries in order
    let mut vals: Vec<u64> = Vec::with_capacity(n_vars);
    let bytes = p_slice.as_bytes();
    let mut i = 0usize;
    while i + 2 < bytes.len() && vals.len() + 1 < n_vars {
        if bytes[i] == b'[' && bytes[i + 1] == b'[' {
            // Find inner `[val]`
            if let Some(rel_inner) = p_slice[i + 2..].find('[') {
                let val_start = i + 2 + rel_inner + 1;
                if let Some(rel_end) = p_slice[val_start..].find(']') {
                    let num_str = &p_slice[val_start..val_start + rel_end];
                    let v = num_str.parse::<u64>().ok()?;
                    let deg_str = &p_slice[i + 2..i + 2 + rel_inner - 1];
                    let root = if deg_str == "-1" { 0 } else { mod_neg(v, p) };
                    vals.push(root);
                    i = val_start + rel_end + 1;
                    continue;
                }
            }
        }
        i += 1;
    }
    if vals.len() + 1 != n_vars {
        return None;
    }
    vals.push(c_last);
    // The last `b` variables are c_1 .. c_b
    let mut delta = 0u64;
    for &bit in &vals[n_vars - b..] {
        if bit > 1 {
            return None;
        }
        delta = (delta << 1) | bit;
    }
    Some(delta)
}

/// Matched cycle-free W=16 Pollard kangaroo walk on the exact b-bit scalar window [0, 2^b - 1].
/// Every jump s_i >= 1 is strictly positive, guaranteeing zero cycles.
/// Returns (recovered_delta, total_gae_group_additions).
pub fn pollard_kangaroo_w16(
    curve: &MontgomeryCurve,
    p_pt: Point,
    q_shifted: Point,
    b: usize,
    seed: u64,
) -> (u64, u64) {
    let width = 1u64 << b;
    let mut rng = Rng::new(seed);
    let mean_jump = (((width as f64).sqrt() * 0.5).round() as u64).max(1);
    let w = 16usize;

    // Build W=16 positive jump sizes with average ~ mean_jump
    let mut jump_scalars = [0u64; 16];
    let mut jump_points = [Point::Inf; 16];
    for i in 0..w {
        let s = if mean_jump <= 1 {
            1 + (i as u64 % 2)
        } else {
            let lo = 1u64;
            let hi = (2 * mean_jump).max(2);
            lo + rng.gen_range(hi - lo + 1)
        };
        jump_scalars[i] = s;
        jump_points[i] = curve.mul(s, p_pt);
    }

    let step_idx = |pt: Point| -> usize {
        match pt {
            Point::Inf => 0,
            Point::Affine(x, _) => ((x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 60) as usize) & 15,
        }
    };

    let mut gae = 0u64;
    // Tame kangaroo starts at width / 2 and takes ~ 2 * sqrt(width) steps
    let tame_steps = (((width as f64).sqrt() * 2.0).ceil() as u64).max(2);
    let mut tame_dist = width / 2;
    let mut tame_pt = curve.mul(tame_dist, p_pt);
    let mut tame_table: HashMap<Point, u64> = HashMap::with_capacity(tame_steps as usize + 2);
    tame_table.insert(tame_pt, tame_dist);
    for _ in 0..tame_steps {
        let idx = step_idx(tame_pt);
        tame_pt = curve.add(tame_pt, jump_points[idx]);
        tame_dist += jump_scalars[idx];
        gae += 1;
        tame_table.entry(tame_pt).or_insert(tame_dist);
    }

    // Wild kangaroo starts at q_shifted + offset_0 and walks until hitting tame_table
    let max_wild = tame_dist + width;
    for restart in 0..128u64 {
        let offset = if restart == 0 {
            0
        } else {
            rng.gen_range(width.max(2))
        };
        let mut wild_dist = offset;
        let mut wild_pt = if offset == 0 {
            q_shifted
        } else {
            gae += 1;
            curve.add(q_shifted, curve.mul(offset, p_pt))
        };
        loop {
            if let Some(&t_pos) = tame_table.get(&wild_pt) {
                if t_pos >= wild_dist {
                    let cand = t_pos - wild_dist;
                    if cand < width && curve.mul(cand, p_pt) == q_shifted {
                        return (cand, gae);
                    }
                }
            }
            if wild_dist > max_wild {
                break;
            }
            let idx = step_idx(wild_pt);
            wild_pt = curve.add(wild_pt, jump_points[idx]);
            wild_dist += jump_scalars[idx];
            gae += 1;
        }
    }
    // Deterministic fallback scan (should never be hit, ensures 100% termination)
    let mut cur = Point::Inf;
    for d in 0..width {
        if cur == q_shifted {
            return (d, gae);
        }
        cur = curve.add(cur, p_pt);
        gae += 1;
    }
    panic!("delta not in b-bit window");
}

#[derive(Clone, Debug)]
pub struct LadderBitSummary {
    pub b: usize,
    pub n_instances: usize,
    pub n_recovered: usize,
    pub n_censored: usize,
    pub mean_d_f4: f64,
    pub mean_rows_reduced: f64,
    pub mean_max_dim: f64,
    pub mean_max_cells: f64,
    pub mean_wall_ms: f64,
    pub rho_mean_gae: f64,
    pub rho_n_recovered: usize,
    pub rho_n_trials: usize,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub curve_params: Vec<(u64, u64, u64)>, // (p, A, N)
    pub per_bit: Vec<LadderBitSummary>,
    pub runs: Vec<MsolveRunResult>,
    pub known_prefix_runs: Vec<MsolveRunResult>,
    pub fit_rows: OlsFit,
    pub fit_dim: OlsFit,
    pub fit_cells: OlsFit,
    pub fit_rho: OlsFit,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel1(
    bit_widths: &[usize],
    curve_bits: &[u32],
    curve_gen_seeds: &[u64],
    instances_per_curve_per_b: usize,
    instance_seed_base: u64,
    known_prefix_bits: &[usize],
    known_prefix_free_bits: usize,
    known_prefix_seed_base: u64,
    msolve_timeout_s: u64,
    rho_trials_per_b: usize,
    rho_seed_base: u64,
) -> Panel1Report {
    let curves: Vec<(MontgomeryCurve, u64, Point)> = curve_bits
        .iter()
        .zip(curve_gen_seeds.iter())
        .map(|(&bits, &seed)| generate_montgomery_prime_subgroup_curve(bits, seed))
        .collect();

    let curve_params = curves.iter().map(|&(c, n, _)| (c.p, c.a, n)).collect();
    let mut all_runs = Vec::new();
    let mut per_bit = Vec::new();

    for &b in bit_widths {
        let mut bit_runs = Vec::new();
        for (ci, &(curve, _n, p_pt)) in curves.iter().enumerate() {
            let mut rng = Rng::new(instance_seed_base + (b as u64) * 1000 + (ci as u64) * 17);
            for _ in 0..instances_per_curve_per_b {
                let delta = rng.gen_range(1u64 << b);
                let r = solve_ladder_msolve(&curve, p_pt, b, delta, &[], msolve_timeout_s);
                bit_runs.push(r);
            }
        }

        // Matched cycle-free W=16 Pollard kangaroo on the identical b-bit window
        let mut rho_gaes = Vec::with_capacity(rho_trials_per_b);
        let mut rho_ok = 0usize;
        for t in 0..rho_trials_per_b {
            let (curve, _n, p_pt) = curves[t % curves.len()];
            let seed = rho_seed_base + (b as u64) * 1000 + t as u64;
            let mut rng = Rng::new(seed ^ 0x55AA_33CC);
            let delta = rng.gen_range(1u64 << b);
            let q_shifted = curve.mul(delta, p_pt);
            let (rec, gae) = pollard_kangaroo_w16(&curve, p_pt, q_shifted, b, seed);
            if rec == delta {
                rho_ok += 1;
            }
            rho_gaes.push(gae as f64);
        }

        let completed: Vec<&MsolveRunResult> = bit_runs.iter().filter(|r| !r.censored).collect();
        let denom = completed.len().max(1) as f64;
        let summary = LadderBitSummary {
            b,
            n_instances: bit_runs.len(),
            n_recovered: bit_runs.iter().filter(|r| r.exact_match).count(),
            n_censored: bit_runs.iter().filter(|r| r.censored).count(),
            mean_d_f4: completed.iter().map(|r| r.d_f4 as f64).sum::<f64>() / denom,
            mean_rows_reduced: completed.iter().map(|r| r.rows_reduced as f64).sum::<f64>()
                / denom,
            mean_max_dim: completed
                .iter()
                .map(|r| r.max_mat_rows.max(r.max_mat_cols) as f64)
                .sum::<f64>()
                / denom,
            mean_max_cells: completed.iter().map(|r| r.max_mat_cells as f64).sum::<f64>() / denom,
            mean_wall_ms: completed.iter().map(|r| r.wall_ms).sum::<f64>() / denom,
            rho_mean_gae: rho_gaes.iter().sum::<f64>() / rho_gaes.len().max(1) as f64,
            rho_n_recovered: rho_ok,
            rho_n_trials: rho_trials_per_b,
        };
        per_bit.push(summary);
        all_runs.extend(bit_runs);
    }

    // Known-prefix positive control
    let mut known_prefix_runs = Vec::new();
    for &b in known_prefix_bits {
        for (ci, &(curve, _n, p_pt)) in curves.iter().enumerate() {
            let mut rng = Rng::new(known_prefix_seed_base + (b as u64) * 100 + ci as u64);
            let delta = rng.gen_range(1u64 << b);
            let n_fixed = b.saturating_sub(known_prefix_free_bits);
            let mut fixed = Vec::with_capacity(n_fixed);
            for j in 1..=n_fixed {
                let bit = (delta >> (b - j)) & 1;
                fixed.push((j, bit));
            }
            let r = solve_ladder_msolve(&curve, p_pt, b, delta, &fixed, msolve_timeout_s);
            known_prefix_runs.push(r);
        }
    }

    let xs: Vec<f64> = per_bit.iter().map(|s| s.b as f64).collect();
    let y_rows: Vec<f64> = per_bit
        .iter()
        .map(|s| s.mean_rows_reduced.max(1.0).log2())
        .collect();
    let y_dim: Vec<f64> = per_bit
        .iter()
        .map(|s| s.mean_max_dim.max(1.0).log2())
        .collect();
    let y_cells: Vec<f64> = per_bit
        .iter()
        .map(|s| s.mean_max_cells.max(1.0).log2())
        .collect();
    let y_rho: Vec<f64> = per_bit
        .iter()
        .map(|s| s.rho_mean_gae.max(1.0).log2())
        .collect();

    Panel1Report {
        curve_params,
        per_bit,
        runs: all_runs,
        known_prefix_runs,
        fit_rows: ols_fit(&xs, &y_rows),
        fit_dim: ols_fit(&xs, &y_dim),
        fit_cells: ols_fit(&xs, &y_cells),
        fit_rho: ols_fit(&xs, &y_rho),
    }
}
