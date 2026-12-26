#![forbid(unsafe_code)]

mod ec;
mod spectral;

use ec::{mod_add, mod_inv, mod_mul, mod_sub, Curve, Point, SplitMix64};
use spectral::{
    abs_circular_corr, abs_pearson, best_label_perm_accuracy, cheeger_sweep, cluster_2d,
    deflated_lanczos, exact_abelian_cayley_spectrum, ols_slope, roc_auc, Graph,
};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::env;
use std::f64::consts::PI;
use std::fs;
use std::path::Path;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Minimal zero-dependency JSON value & parser for SEEDS.json
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
enum JVal {
    Null,
    Bool,
    Num(f64),
    Str(String),
    Arr(Vec<JVal>),
    Obj(BTreeMap<String, JVal>),
}

impl JVal {
    fn as_obj(&self) -> &BTreeMap<String, JVal> {
        match self {
            JVal::Obj(m) => m,
            _ => panic!("expected JSON object"),
        }
    }
    fn as_arr(&self) -> &[JVal] {
        match self {
            JVal::Arr(v) => v,
            _ => panic!("expected JSON array"),
        }
    }
    fn as_str(&self) -> &str {
        match self {
            JVal::Str(s) => s,
            _ => panic!("expected JSON string"),
        }
    }
    fn as_u64(&self) -> u64 {
        match self {
            JVal::Num(x) => *x as u64,
            _ => panic!("expected JSON number"),
        }
    }
    fn as_usize(&self) -> usize {
        self.as_u64() as usize
    }
    fn get(&self, key: &str) -> &JVal {
        self.as_obj()
            .get(key)
            .unwrap_or_else(|| panic!("missing JSON key: {key}"))
    }
}

struct JsonParser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> JsonParser<'a> {
    fn new(src: &'a str) -> Self {
        Self {
            bytes: src.as_bytes(),
            pos: 0,
        }
    }
    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }
    fn peek(&mut self) -> u8 {
        self.skip_ws();
        self.bytes[self.pos]
    }
    fn parse_val(&mut self) -> JVal {
        match self.peek() {
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b'"' => JVal::Str(self.parse_str()),
            b't' => {
                self.pos += 4;
                JVal::Bool
            }
            b'f' => {
                self.pos += 5;
                JVal::Bool
            }
            b'n' => {
                self.pos += 4;
                JVal::Null
            }
            _ => self.parse_num(),
        }
    }
    fn parse_str(&mut self) -> String {
        self.skip_ws();
        assert_eq!(self.bytes[self.pos], b'"');
        self.pos += 1;
        let mut s = String::new();
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            self.pos += 1;
            if b == b'"' {
                break;
            }
            if b == b'\\' {
                let esc = self.bytes[self.pos];
                self.pos += 1;
                match esc {
                    b'"' => s.push('"'),
                    b'\\' => s.push('\\'),
                    b'n' => s.push('\n'),
                    b't' => s.push('\t'),
                    _ => s.push(esc as char),
                }
            } else {
                s.push(b as char);
            }
        }
        s
    }
    fn parse_num(&mut self) -> JVal {
        self.skip_ws();
        let start = self.pos;
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            if b.is_ascii_digit() || matches!(b, b'-' | b'+' | b'.' | b'e' | b'E') {
                self.pos += 1;
            } else {
                break;
            }
        }
        let s = std::str::from_utf8(&self.bytes[start..self.pos]).expect("utf8 num");
        JVal::Num(s.parse::<f64>().expect("parse f64"))
    }
    fn parse_arr(&mut self) -> JVal {
        self.skip_ws();
        assert_eq!(self.bytes[self.pos], b'[');
        self.pos += 1;
        let mut out = Vec::new();
        loop {
            if self.peek() == b']' {
                self.pos += 1;
                break;
            }
            out.push(self.parse_val());
            if self.peek() == b',' {
                self.pos += 1;
            }
        }
        JVal::Arr(out)
    }
    fn parse_obj(&mut self) -> JVal {
        self.skip_ws();
        assert_eq!(self.bytes[self.pos], b'{');
        self.pos += 1;
        let mut map = BTreeMap::new();
        loop {
            if self.peek() == b'}' {
                self.pos += 1;
                break;
            }
            let k = self.parse_str();
            assert_eq!(self.peek(), b':');
            self.pos += 1;
            let v = self.parse_val();
            map.insert(k, v);
            if self.peek() == b',' {
                self.pos += 1;
            }
        }
        JVal::Obj(map)
    }
}

fn j_esc(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            _ => out.push(ch),
        }
    }
    out.push('"');
    out
}

fn f64_json(v: f64) -> String {
    if !v.is_finite() {
        "0.0".to_string()
    } else {
        format!("{v:.8}")
    }
}

// ---------------------------------------------------------------------------
// Data structures for results
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct CurveCfg {
    label: String,
    curve: Curve,
}

#[derive(Clone, Debug)]
struct CurveEmlData {
    cfg: CurveCfg,
    pts: Vec<Point>,
    s3_shifts: Vec<usize>,
    s3_lam_star: f64,
    cay_shifts: Vec<usize>,
    cay_lam_star: f64,
}

#[derive(Clone, Debug)]
struct CycleCtrlRes {
    label: String,
    bits: usize,
    n: usize,
    exact_lambda2: f64,
    lanczos_lambda2: f64,
    lambda2_abs_err: f64,
    spectral_gap: f64,
    gap_times_n2: f64,
    circular_corr: f64,
    cyclic_order_accuracy: f64,
}

#[derive(Clone, Debug)]
struct CosetCtrlRes {
    label: String,
    p: u64,
    n: usize,
    cosets: usize,
    d_in: usize,
    d_out: usize,
    lambda2: f64,
    lambda3: f64,
    cheeger_h: f64,
    coset_accuracy: f64,
}

#[derive(Clone, Debug)]
struct CayleyCurveRRes {
    label: String,
    bits: usize,
    n: usize,
    r: usize,
    degree: usize,
    lambda2: f64,
    lambda_star: f64,
    spectral_gap: f64,
    ramanujan_bound: f64,
    ramanujan_ratio: f64,
    t_mix_quarter: usize,
    lanczos_crosscheck_err: Option<f64>,
}

#[derive(Clone, Debug)]
struct LeakageMetrics {
    abs_corr_cos_k: f64,
    auc_half: f64,
    auc_lsb: f64,
    auc_mod3: f64,
}

#[derive(Clone, Debug)]
struct CoordGraphCurveRes {
    label: String,
    bits: usize,
    n: usize,
    // S3-relation graph G_S3(B) (32-regular exact sum graph)
    s3_degree: usize,
    s3_lambda2: f64,
    s3_lambda3: f64,
    s3_lambda_star: f64,
    s3_dft_err: f64,
    s3_simple_lambda2: f64,
    s3_cheeger_h: f64,
    s3_abelian_null_lam2_mean: f64,
    s3_abelian_null_lam2_std: f64,
    s3_abelian_null_lam2_z: f64,
    s3_abelian_null_h_mean: f64,
    s3_abelian_null_h_std: f64,
    s3_abelian_null_h_z: f64,
    s3_er_null_lam2_mean: f64,
    s3_er_null_lam2_std: f64,
    s3_er_null_h_mean: f64,
    s3_er_null_h_std: f64,
    s3_leak: LeakageMetrics,
    // x-window proximity graph G_x(delta)
    gx_delta: u64,
    gx_avg_deg: f64,
    gx_lambda2: f64,
    gx_cheeger_h: f64,
    gx_corr_x: f64,
    gx_leak: LeakageMetrics,
    // ER null leakage (mean across replicates for reference)
    er_leak_corr_mean: f64,
    er_leak_corr_std: f64,
    er_leak_auc_std: f64,
}

#[derive(Clone, Debug)]
struct EmlGraphRes {
    label: String,
    graph_kind: String,
    n: usize,
    degree: usize,
    lambda_star: f64,
    mu_star: f64,
    pairs_tested: usize,
    violations: usize,
    tight_violations: usize,
    max_ratio_std: f64,
    max_ratio_tight: f64,
}

#[derive(Clone, Debug)]
struct RhoCellRes {
    label: String,
    bits: usize,
    n: usize,
    r: usize,
    trials: usize,
    verified: usize,
    cayley_lambda2: f64,
    cayley_spectral_gap: f64,
    mean_steps: f64,
    birthday_floor: f64,
    teske_ratio: f64,
}

// ---------------------------------------------------------------------------
// Graph constructors
// ---------------------------------------------------------------------------

fn build_scrambled_cycle(n: usize, seed: u64) -> (Graph, Vec<usize>) {
    let mut rng = SplitMix64::new(seed);
    // perm[u] = true discrete log k of vertex u
    let mut perm: Vec<usize> = (0..n).collect();
    rng.shuffle(&mut perm);
    let mut inv_perm = vec![0usize; n];
    for (u, &k) in perm.iter().enumerate() {
        inv_perm[k] = u;
    }
    let mut g = Graph::new(n);
    for k in 0..n {
        let u = inv_perm[k];
        let v = inv_perm[(k + 1) % n];
        g.add_undirected_edge(u, v);
    }
    (g, perm)
}

fn build_planted_coset_graph(
    n: usize,
    cosets: usize,
    d_in: usize,
    d_out: usize,
    seed: u64,
) -> (Graph, Vec<usize>) {
    let mut rng = SplitMix64::new(seed);
    let mut perm: Vec<usize> = (0..n).collect();
    rng.shuffle(&mut perm);
    let mut inv_perm = vec![0usize; n];
    for (u, &k) in perm.iter().enumerate() {
        inv_perm[k] = u;
    }
    // Group true scalars by coset k mod cosets
    let mut by_coset: Vec<Vec<usize>> = vec![Vec::new(); cosets];
    for k in 0..n {
        by_coset[k % cosets].push(k);
    }
    let mut g = Graph::new(n);
    // Intra-coset: symmetric random shifts inside each coset (d_in / 2 shifts per coset -> exact d_in-regular intra)
    let half_in = d_in / 2;
    let q = n / cosets;
    let mut in_shifts: Vec<usize> = Vec::with_capacity(half_in);
    let mut used_s = HashSet::new();
    while in_shifts.len() < half_in {
        let s = 1 + rng.next_usize(q - 1);
        let canon = s.min(q - s);
        if used_s.insert(canon) {
            in_shifts.push(canon);
        }
    }
    for members in by_coset.iter().take(cosets) {
        for idx in 0..members.len() {
            let u = inv_perm[members[idx]];
            for &s in &in_shifts {
                let v = inv_perm[members[(idx + s) % members.len()]];
                g.add_undirected_edge(u, v);
            }
        }
    }
    // Inter-coset weak bridges: d_out edges per vertex connecting to another coset
    for _ in 0..d_out {
        for idx in 0..q {
            if cosets == 2 {
                let j = (idx + rng.next_usize(q)) % q;
                let u = inv_perm[by_coset[0][idx]];
                let v = inv_perm[by_coset[1][j]];
                g.add_undirected_edge(u, v);
            } else {
                // 3-coset weak cycle bridges (every vertex gets ~1 cross-coset edge on average, or 2 half-bridges)
                let c0 = idx % 3;
                let c1 = (c0 + 1) % 3;
                let j = rng.next_usize(q);
                let u = inv_perm[by_coset[c0][idx]];
                let v = inv_perm[by_coset[c1][j]];
                g.add_undirected_edge(u, v);
            }
        }
    }
    (g, perm)
}

fn build_abelian_cayley_graph(n: usize, shifts: &[usize]) -> Graph {
    let mut g = Graph::new(n);
    for u in 0..n {
        for &s in shifts {
            let v1 = (u + s) % n;
            let v2 = (u + n - s) % n;
            g.adj[u].push(v1);
            g.adj[u].push(v2);
        }
    }
    g
}

/// Exact 2*|B|-regular S3 sum graph G_S3(B): edge (u, v) iff u + v in R_B (where R_B = +-shifts_k).
fn build_abelian_sum_graph(n: usize, pos_shifts: &[usize], include_self_loops: bool) -> Graph {
    let mut g = Graph::new(n);
    let mut r_all = Vec::with_capacity(2 * pos_shifts.len());
    for &s in pos_shifts {
        r_all.push(s);
        r_all.push((n - s) % n);
    }
    for u in 0..n {
        for &r in &r_all {
            let v = (r + n - u) % n;
            if include_self_loops || v != u {
                g.adj[u].push(v);
            }
        }
    }
    g
}

fn build_erdos_renyi(n: usize, target_avg_deg: f64, seed: u64) -> Graph {
    let mut rng = SplitMix64::new(seed);
    let p = (target_avg_deg / ((n - 1) as f64)).clamp(0.0, 1.0);
    let mut g = Graph::new(n);
    for u in 0..n {
        for v in (u + 1)..n {
            if rng.next_f64() < p {
                g.add_undirected_edge(u, v);
            }
        }
    }
    g
}

/// Build x-window proximity graph G_x(delta) on the N-1 affine points of E(F_p)
/// (indexed 0..N-1 corresponding to k = 1..N-1), choosing delta for target avg degree ~ target_deg.
fn build_x_proximity_graph(pts: &[Point], p: u64, target_deg: usize) -> (Graph, u64, Vec<usize>, Vec<f64>) {
    let m = pts.len() - 1; // affine points k = 1..N-1
    let mut x_coords: Vec<(u64, usize)> = Vec::with_capacity(m);
    for (idx, pt) in pts.iter().enumerate().skip(1) {
        if let Point::Affine(x, _) = *pt {
            x_coords.push((x, idx));
        }
    }
    // Estimate delta: average density is ~ 2*(N-1)/(2p) ~ 1 point per unit x, so +-delta gives ~ 2*delta neighbors.
    let delta = (((target_deg as f64) * (p as f64)) / (2.0 * (m as f64))).round().max(1.0) as u64;
    let mut sorted = x_coords.clone();
    sorted.sort_by_key(|&(x, _)| x);

    let mut g = Graph::new(m);
    for i in 0..m {
        let (xi, ki) = sorted[i];
        let ui = ki - 1;
        let mut j = i + 1;
        while j < m && sorted[j].0 - xi <= delta {
            let vj = sorted[j].1 - 1;
            g.add_undirected_edge(ui, vj);
            j += 1;
        }
    }
    let ks: Vec<usize> = (1..pts.len()).collect();
    let xs: Vec<f64> = pts[1..]
        .iter()
        .map(|pt| match *pt {
            Point::Affine(x, _) => x as f64,
            Point::Inf => 0.0,
        })
        .collect();
    (g, delta, ks, xs)
}

fn evaluate_scalar_leakage(v2: &[f64], ks: &[usize], n: usize) -> LeakageMetrics {
    let two_pi_over_n = 2.0 * PI / (n as f64);
    let cos_k: Vec<f64> = ks.iter().map(|&k| (two_pi_over_n * (k as f64)).cos()).collect();
    let abs_corr_cos_k = abs_pearson(v2, &cos_k);

    let half_pos: Vec<bool> = ks.iter().map(|&k| k < n / 2).collect();
    let lsb_pos: Vec<bool> = ks.iter().map(|&k| (k & 1) == 1).collect();
    let mod3_pos: Vec<bool> = ks.iter().map(|&k| (k % 3) == 0).collect();

    // Since v2 is defined up to sign (+v2 vs -v2), AUC is symmetric around 0.5;
    // keep raw AUC(v2) to inspect signed centering around 0.500 and also measure |AUC - 0.5| via cohort stats.
    LeakageMetrics {
        abs_corr_cos_k,
        auc_half: roc_auc(v2, &half_pos),
        auc_lsb: roc_auc(v2, &lsb_pos),
        auc_mod3: roc_auc(v2, &mod3_pos),
    }
}

fn mean_std(vals: &[f64]) -> (f64, f64) {
    let n = vals.len() as f64;
    if n == 0.0 {
        return (0.0, 0.0);
    }
    let m = vals.iter().sum::<f64>() / n;
    let var = vals.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / n;
    (m, var.sqrt())
}

// ---------------------------------------------------------------------------
// Panel 1: Positive Controls
// ---------------------------------------------------------------------------

fn run_panel1(cfg: &JVal) -> (Vec<CycleCtrlRes>, Vec<CosetCtrlRes>) {
    let base_seed = cfg.get("seed").as_u64();
    let mut cyc_results = Vec::new();
    for (idx, item) in cfg.get("cycle_controls").as_arr().iter().enumerate() {
        let label = item.get("label").as_str().to_string();
        let bits = item.get("bits").as_usize();
        let n = item.get("n").as_usize();
        let (g, perm) = build_scrambled_cycle(n, base_seed ^ ((idx as u64 + 1) * 0x10001));

        // Monotone lazy-walk power ((I + A_norm)/2)^128 amplifies top gap cleanly even at N=2003
        let res1 = deflated_lanczos(&g, 110, 128, &[], base_seed ^ 0xA100 ^ (idx as u64));
        let res2 = deflated_lanczos(
            &g,
            110,
            128,
            std::slice::from_ref(&res1.v2),
            base_seed ^ 0xB200 ^ (idx as u64),
        );

        let exact_lam2 = (2.0 * PI / (n as f64)).cos();
        let gap = 1.0 - exact_lam2;
        let theta: Vec<f64> = res1
            .v2
            .iter()
            .zip(res2.v2.iter())
            .map(|(&x, &y)| y.atan2(x))
            .collect();
        let phi: Vec<f64> = perm
            .iter()
            .map(|&k| 2.0 * PI * (k as f64) / (n as f64))
            .collect();
        let circ_corr = abs_circular_corr(&theta, &phi);

        // Recover cyclic order by sorting vertices by angle theta
        let mut order: Vec<(f64, usize)> = theta
            .iter()
            .enumerate()
            .map(|(u, &th)| (th, perm[u]))
            .collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut adj_hits = 0usize;
        for i in 0..n {
            let k1 = order[i].1;
            let k2 = order[(i + 1) % n].1;
            let diff = (k2 + n - k1) % n;
            if diff == 1 || diff == n - 1 {
                adj_hits += 1;
            }
        }
        let cyclic_order_accuracy = (adj_hits as f64) / (n as f64);

        cyc_results.push(CycleCtrlRes {
            label,
            bits,
            n,
            exact_lambda2: exact_lam2,
            lanczos_lambda2: res1.lambda2,
            lambda2_abs_err: (res1.lambda2 - exact_lam2).abs(),
            spectral_gap: gap,
            gap_times_n2: gap * (n as f64) * (n as f64),
            circular_corr: circ_corr,
            cyclic_order_accuracy,
        });
    }

    let mut coset_results = Vec::new();
    for (idx, item) in cfg.get("coset_controls").as_arr().iter().enumerate() {
        let label = item.get("label").as_str().to_string();
        let p = item.get("p").as_u64();
        let a = item.get("a").as_u64();
        let b = item.get("b").as_u64();
        let n = item.get("n").as_usize();
        let cosets = item.get("cosets").as_usize();
        let gx = item.get("gx").as_u64();
        let gy = item.get("gy").as_u64();
        let d_in = item.get("d_in").as_usize();
        let d_out = item.get("d_out").as_usize();

        let curve = Curve {
            p,
            a,
            b,
            n: n as u64,
            gen: Point::Affine(gx, gy),
        };
        assert!(curve.is_on_curve(curve.gen));
        let pts = curve.enumerate_table();
        assert_eq!(pts.len(), n);

        let (g, perm) = build_planted_coset_graph(
            n,
            cosets,
            d_in,
            d_out,
            base_seed ^ 0xC300 ^ ((idx as u64 + 1) * 0x20003),
        );
        let lres = deflated_lanczos(&g, 80, 1, &[], base_seed ^ 0xD400 ^ (idx as u64));
        let h_g = cheeger_sweep(&g, &lres.v2);
        let truth: Vec<usize> = perm.iter().map(|&k| k % cosets).collect();
        let pred: Vec<usize> = if cosets == 2 {
            lres.v2.iter().map(|&x| usize::from(x >= 0.0)).collect()
        } else {
            cluster_2d(&lres.v2, &lres.v3, cosets)
        };
        let acc = best_label_perm_accuracy(&pred, &truth, cosets);

        coset_results.push(CosetCtrlRes {
            label,
            p,
            n,
            cosets,
            d_in,
            d_out,
            lambda2: lres.lambda2,
            lambda3: lres.lambda3,
            cheeger_h: h_g,
            coset_accuracy: acc,
        });
    }

    (cyc_results, coset_results)
}

// ---------------------------------------------------------------------------
// Panel 2: Exact Cayley Spectrum & Coordinate-Graph Fiedler Audit
// ---------------------------------------------------------------------------

fn sample_unique_shifts(n: usize, r: usize, rng: &mut SplitMix64) -> Vec<usize> {
    let half = (n - 1) / 2;
    let mut used = HashSet::with_capacity(r);
    let mut shifts = Vec::with_capacity(r);
    while shifts.len() < r {
        let s = 1 + rng.next_usize(half);
        if used.insert(s) {
            shifts.push(s);
        }
    }
    shifts
}

struct Panel2Out {
    cayley_cells: Vec<CayleyCurveRRes>,
    coord_curves: Vec<CoordGraphCurveRes>,
    eml_inputs: Vec<CurveEmlData>,
}

fn run_panel2(cfg: &JVal) -> Panel2Out {
    let base_seed = cfg.get("seed").as_u64();
    let r_values: Vec<usize> = cfg
        .get("cayley_r_values")
        .as_arr()
        .iter()
        .map(JVal::as_usize)
        .collect();
    let s3_x_count = cfg.get("s3_factor_base_x_count").as_usize();
    let gx_target_deg = cfg.get("x_window_target_degree").as_usize();
    let null_reps = cfg.get("null_replicates").as_usize();
    let lanczos_steps = cfg.get("lanczos_steps").as_usize();

    let mut cayley_cells = Vec::new();
    let mut coord_curves = Vec::new();
    let mut eml_inputs = Vec::new();

    for (cidx, cval) in cfg.get("curves").as_arr().iter().enumerate() {
        let label = cval.get("label").as_str().to_string();
        let bits = cval.get("bits").as_usize();
        let p = cval.get("p").as_u64();
        let a = cval.get("a").as_u64();
        let b = cval.get("b").as_u64();
        let n = cval.get("n_prime").as_usize();
        let gx = cval.get("gx").as_u64();
        let gy = cval.get("gy").as_u64();
        let curve = Curve {
            p,
            a,
            b,
            n: n as u64,
            gen: Point::Affine(gx, gy),
        };
        assert!(curve.is_on_curve(curve.gen));
        let pts = curve.enumerate_table();
        assert_eq!(pts.len(), n);

        // 2A: Exact Abelian r-adding Cayley graphs
        let mut r16_shifts = Vec::new();
        let mut r16_lam_star = 0.0;
        for &r in &r_values {
            let mut rng = SplitMix64::new(
                base_seed ^ ((cidx as u64 + 1) * 0x9E37) ^ ((r as u64) * 0x10007),
            );
            let shifts = sample_unique_shifts(n, r, &mut rng);
            let spec = exact_abelian_cayley_spectrum(n, &shifts, true);
            let d = 2 * r;
            let ram = 2.0 * ((d - 1) as f64).sqrt() / (d as f64);

            // Cross-check exact DFT lambda_star against zero-dep deflated Lanczos for r=16
            let lanczos_err = if r == 16 {
                r16_shifts = shifts.clone();
                r16_lam_star = spec.lambda_star;
                let cg = build_abelian_cayley_graph(n, &shifts);
                let lres = deflated_lanczos(&cg, lanczos_steps, 1, &[], base_seed ^ 0x5555 ^ (cidx as u64));
                Some((lres.lambda_star - spec.lambda_star).abs())
            } else {
                None
            };

            cayley_cells.push(CayleyCurveRRes {
                label: label.clone(),
                bits,
                n,
                r,
                degree: d,
                lambda2: spec.lambda2,
                lambda_star: spec.lambda_star,
                spectral_gap: spec.spectral_gap,
                ramanujan_bound: ram,
                ramanujan_ratio: spec.lambda_star / ram,
                t_mix_quarter: spec.t_mix_quarter,
                lanczos_crosscheck_err: lanczos_err,
            });
        }

        // 2B: Coordinate-induced S3-relation graph G_S3(B)
        // Smallest s3_x_count valid x-coordinates on E(F_p)
        let mut x_to_k: BTreeMap<u64, usize> = BTreeMap::new();
        for (k, pt) in pts.iter().enumerate().skip(1) {
            if let Point::Affine(x, y) = *pt {
                if y < p / 2 {
                    x_to_k.entry(x).or_insert(k.min(n - k));
                }
            }
        }
        let s3_shifts: Vec<usize> = x_to_k.values().take(s3_x_count).copied().collect();
        assert_eq!(s3_shifts.len(), s3_x_count);
        let s3_deg = 2 * s3_x_count;
        let g_s3 = build_abelian_sum_graph(n, &s3_shifts, true);
        let s3_spec_exact = exact_abelian_cayley_spectrum(n, &s3_shifts, false);
        let s3_lres = deflated_lanczos(&g_s3, lanczos_steps, 1, &[], base_seed ^ 0x7777 ^ (cidx as u64));
        let s3_dft_err = (s3_lres.lambda_star - s3_spec_exact.lambda_star).abs();
        let s3_h = cheeger_sweep(&g_s3, &s3_lres.v2);

        // Loopless simple S3 variant check
        let g_s3_simple = build_abelian_sum_graph(n, &s3_shifts, false);
        let s3_simple_lres = deflated_lanczos(&g_s3_simple, 80, 1, &[], base_seed ^ 0x7799 ^ (cidx as u64));

        // 2C: Fiedler scalar-leakage audit on G_S3(B)
        let ks_all: Vec<usize> = (0..n).collect();
        let s3_leak = evaluate_scalar_leakage(&s3_lres.v2, &ks_all, n);

        // Matched random Abelian sum-graph null (16 replicates)
        let mut ab_lam2s = Vec::with_capacity(null_reps);
        let mut ab_hs = Vec::with_capacity(null_reps);
        for rep in 0..null_reps {
            let mut rng = SplitMix64::new(
                base_seed ^ 0x1111_0000 ^ ((cidx as u64) << 8) ^ (rep as u64),
            );
            let rshifts = sample_unique_shifts(n, s3_x_count, &mut rng);
            // For sum graph with symmetric shifts +-S, eigenvalues are +- (1/|B|) sum cos(2pi j s/N),
            // so max positive eigenvalue lambda2 == lambda_star!
            let rspec = exact_abelian_cayley_spectrum(n, &rshifts, false);
            ab_lam2s.push(rspec.lambda_star);
            let rg = build_abelian_sum_graph(n, &rshifts, true);
            let rl = deflated_lanczos(&rg, 72, 1, &[], base_seed ^ 0x2222_0000 ^ ((cidx as u64) << 8) ^ (rep as u64));
            ab_hs.push(cheeger_sweep(&rg, &rl.v2));
        }
        let (ab_lam2_m, ab_lam2_s) = mean_std(&ab_lam2s);
        let (ab_h_m, ab_h_s) = mean_std(&ab_hs);
        let ab_lam2_z = if ab_lam2_s > 1e-12 {
            (s3_lres.lambda2 - ab_lam2_m) / ab_lam2_s
        } else {
            0.0
        };
        let ab_h_z = if ab_h_s > 1e-12 {
            (s3_h - ab_h_m) / ab_h_s
        } else {
            0.0
        };

        // Matched Erdos-Renyi G(N, d/N) null (16 replicates)
        let mut er_lam2s = Vec::with_capacity(null_reps);
        let mut er_hs = Vec::with_capacity(null_reps);
        let mut er_corrs = Vec::with_capacity(null_reps);
        let mut er_aucs = Vec::with_capacity(null_reps);
        for rep in 0..null_reps {
            let eg = build_erdos_renyi(
                n,
                s3_deg as f64,
                base_seed ^ 0x3333_0000 ^ ((cidx as u64) << 8) ^ (rep as u64),
            );
            let el = deflated_lanczos(&eg, 72, 1, &[], base_seed ^ 0x4444_0000 ^ ((cidx as u64) << 8) ^ (rep as u64));
            er_lam2s.push(el.lambda2);
            er_hs.push(cheeger_sweep(&eg, &el.v2));
            let lk = evaluate_scalar_leakage(&el.v2, &ks_all, n);
            er_corrs.push(lk.abs_corr_cos_k);
            er_aucs.push(lk.auc_half);
        }
        let (er_lam2_m, er_lam2_s) = mean_std(&er_lam2s);
        let (er_h_m, er_h_s) = mean_std(&er_hs);
        let (er_corr_m, er_corr_s) = mean_std(&er_corrs);
        let (_, er_auc_s) = mean_std(&er_aucs);

        // 2B: x-window proximity graph G_x(delta)
        let (g_x, gx_delta, gx_ks, gx_xs) = build_x_proximity_graph(&pts, p, gx_target_deg);
        let gx_avg_deg = g_x.avg_degree();
        // Use monotone lazy-walk power ((I + A_norm)/2)^8 on G_x(delta) to resolve top geometric mode
        let gx_lres = deflated_lanczos(&g_x, 90, 8, &[], base_seed ^ 0x8888 ^ (cidx as u64));
        let gx_h = cheeger_sweep(&g_x, &gx_lres.v2);
        let gx_corr_x = abs_pearson(&gx_lres.v2, &gx_xs);
        let gx_leak = evaluate_scalar_leakage(&gx_lres.v2, &gx_ks, n);

        coord_curves.push(CoordGraphCurveRes {
            label: label.clone(),
            bits,
            n,
            s3_degree: s3_deg,
            s3_lambda2: s3_lres.lambda2,
            s3_lambda3: s3_lres.lambda3,
            s3_lambda_star: s3_spec_exact.lambda_star,
            s3_dft_err,
            s3_simple_lambda2: s3_simple_lres.lambda2,
            s3_cheeger_h: s3_h,
            s3_abelian_null_lam2_mean: ab_lam2_m,
            s3_abelian_null_lam2_std: ab_lam2_s,
            s3_abelian_null_lam2_z: ab_lam2_z,
            s3_abelian_null_h_mean: ab_h_m,
            s3_abelian_null_h_std: ab_h_s,
            s3_abelian_null_h_z: ab_h_z,
            s3_er_null_lam2_mean: er_lam2_m,
            s3_er_null_lam2_std: er_lam2_s,
            s3_er_null_h_mean: er_h_m,
            s3_er_null_h_std: er_h_s,
            s3_leak,
            gx_delta,
            gx_avg_deg,
            gx_lambda2: gx_lres.lambda2,
            gx_cheeger_h: gx_h,
            gx_corr_x,
            gx_leak,
            er_leak_corr_mean: er_corr_m,
            er_leak_corr_std: er_corr_s,
            er_leak_auc_std: er_auc_s,
        });

        eml_inputs.push(CurveEmlData {
            cfg: CurveCfg { label, curve },
            pts,
            s3_shifts,
            s3_lam_star: s3_spec_exact.lambda_star,
            cay_shifts: r16_shifts,
            cay_lam_star: r16_lam_star,
        });
    }

    Panel2Out {
        cayley_cells,
        coord_curves,
        eml_inputs,
    }
}

// ---------------------------------------------------------------------------
// Panel 3: Expander Mixing Lemma & 12..18b r-Adding Pollard Rho
// ---------------------------------------------------------------------------

struct EmlTask<'a> {
    label: &'a str,
    graph_kind: &'a str,
    g: &'a Graph,
    pts: &'a [Point],
    p: u64,
    degree: usize,
    lambda_star: f64,
    pairs_per_family: usize,
    seed: u64,
}

fn verify_eml_on_graph(task: &EmlTask<'_>) -> EmlGraphRes {
    let label = task.label;
    let graph_kind = task.graph_kind;
    let g = task.g;
    let pts = task.pts;
    let p = task.p;
    let degree = task.degree;
    let lambda_star = task.lambda_star;
    let pairs_per_family = task.pairs_per_family;
    let seed = task.seed;
    let n = g.n;
    let mu_star = (degree as f64) * lambda_star;
    let mut rng = SplitMix64::new(seed);

    // Precompute x-coordinates for x-interval subsets
    let mut x_order: Vec<(u64, usize)> = Vec::with_capacity(n);
    for (k, pt) in pts.iter().enumerate() {
        let xv = match *pt {
            Point::Inf => p,
            Point::Affine(x, _) => x,
        };
        x_order.push((xv, k));
    }
    x_order.sort_by_key(|&(x, _)| x);
    let x_sorted_verts: Vec<usize> = x_order.iter().map(|&(_, k)| k).collect();

    let mut in_b = vec![false; n];
    let mut pairs_tested = 0usize;
    let mut violations = 0usize;
    let mut tight_violations = 0usize;
    let mut max_ratio_std = 0.0f64;
    let mut max_ratio_tight = 0.0f64;

    let mut check_pair = |a_verts: &[usize], b_verts: &[usize], in_b: &mut [bool]| {
        if a_verts.is_empty() || b_verts.is_empty() {
            return;
        }
        for &v in b_verts {
            in_b[v] = true;
        }
        let mut e_ab = 0usize;
        for &u in a_verts {
            for &v in &g.adj[u] {
                if in_b[v] {
                    e_ab += 1;
                }
            }
        }
        for &v in b_verts {
            in_b[v] = false;
        }

        let na = a_verts.len() as f64;
        let nb = b_verts.len() as f64;
        let nf = n as f64;
        let expected = ((degree as f64) / nf) * na * nb;
        let disc = ((e_ab as f64) - expected).abs();
        let bound_std = mu_star * (na * nb).sqrt();
        let bound_tight = mu_star * (na * (1.0 - na / nf) * nb * (1.0 - nb / nf)).sqrt();

        pairs_tested += 1;
        if disc > bound_std + 1e-9 {
            violations += 1;
        }
        if disc > bound_tight + 1e-9 {
            tight_violations += 1;
        }
        if bound_std > 1e-12 {
            let r = disc / bound_std;
            if r > max_ratio_std {
                max_ratio_std = r;
            }
        }
        if bound_tight > 1e-12 {
            let r = disc / bound_tight;
            if r > max_ratio_tight {
                max_ratio_tight = r;
            }
        }
    };

    // Family 1: x-intervals
    for _ in 0..pairs_per_family {
        let la = 4 + rng.next_usize(n / 2);
        let lb = 4 + rng.next_usize(n / 2);
        let sa = rng.next_usize(n - la);
        let sb = rng.next_usize(n - lb);
        check_pair(&x_sorted_verts[sa..sa + la], &x_sorted_verts[sb..sb + lb], &mut in_b);
    }

    // Family 2: scalar-intervals (mod N)
    let mut a_buf = Vec::with_capacity(n / 2);
    let mut b_buf = Vec::with_capacity(n / 2);
    for _ in 0..pairs_per_family {
        let la = 4 + rng.next_usize(n / 2);
        let lb = 4 + rng.next_usize(n / 2);
        let sa = rng.next_usize(n);
        let sb = rng.next_usize(n);
        a_buf.clear();
        b_buf.clear();
        for i in 0..la {
            a_buf.push((sa + i) % n);
        }
        for i in 0..lb {
            b_buf.push((sb + i) % n);
        }
        check_pair(&a_buf, &b_buf, &mut in_b);
    }

    // Family 3: uniform random subsets
    let mut perm: Vec<usize> = (0..n).collect();
    for _ in 0..pairs_per_family {
        let la = 4 + rng.next_usize(n / 2);
        let lb = 4 + rng.next_usize(n / 2);
        rng.shuffle(&mut perm);
        a_buf.clear();
        a_buf.extend_from_slice(&perm[..la]);
        rng.shuffle(&mut perm);
        b_buf.clear();
        b_buf.extend_from_slice(&perm[..lb]);
        check_pair(&a_buf, &b_buf, &mut in_b);
    }

    EmlGraphRes {
        label: label.to_string(),
        graph_kind: graph_kind.to_string(),
        n,
        degree,
        lambda_star,
        mu_star,
        pairs_tested,
        violations,
        tight_violations,
        max_ratio_std,
        max_ratio_tight,
    }
}

/// Live verified r-adding Pollard rho solve on E(F_p) measuring exact collision steps.
fn solve_r_adding_rho(curve: &Curve, target_q: Point, r: usize, seed: u64) -> (u64, usize) {
    let n = curve.n;
    let mut rng = SplitMix64::new(seed);
    let mut steps = Vec::with_capacity(r);
    for _ in 0..r {
        let ai = 1 + (rng.next_u64() % (n - 1));
        let bi = 1 + (rng.next_u64() % (n - 1));
        let mi = curve.add(curve.mul(ai, curve.gen), curve.mul(bi, target_q));
        steps.push((ai, bi, mi));
    }

    let mut seen: HashMap<Point, (u64, u64)> = HashMap::with_capacity(2048);
    let mut ca = 1 + (rng.next_u64() % (n - 1));
    let mut cb = 1 + (rng.next_u64() % (n - 1));
    let mut x = curve.add(curve.mul(ca, curve.gen), curve.mul(cb, target_q));
    seen.insert(x, (ca, cb));

    let mut total_steps = 0usize;
    let max_steps = (40 * n as usize).max(100_000);
    while total_steps < max_steps {
        let part = match x {
            Point::Inf => 0usize,
            Point::Affine(xv, _) => (xv as usize) % r,
        };
        let (ai, bi, mi) = steps[part];
        x = curve.add(x, mi);
        ca = mod_add(ca, ai, n);
        cb = mod_add(cb, bi, n);
        total_steps += 1;

        if let Some(&(oa, ob)) = seen.get(&x) {
            let db = mod_sub(cb, ob, n);
            if db != 0 {
                if let Some(inv_db) = mod_inv(db, n) {
                    let k_rec = mod_mul(mod_sub(oa, ca, n), inv_db, n);
                    return (k_rec, total_steps);
                }
            }
            // Trivial self-collision (db == 0): re-seed current walk position
            ca = 1 + (rng.next_u64() % (n - 1));
            cb = 1 + (rng.next_u64() % (n - 1));
            x = curve.add(curve.mul(ca, curve.gen), curve.mul(cb, target_q));
        } else {
            seen.insert(x, (ca, cb));
        }
    }
    panic!("r-adding rho exceeded max_steps for n={n}, r={r}");
}

fn run_panel3(cfg: &JVal, p2_curves: &[CurveEmlData]) -> (Vec<EmlGraphRes>, Vec<RhoCellRes>) {
    let base_seed = cfg.get("seed").as_u64();
    let pairs_per_fam = cfg.get("eml_pairs_per_curve_family").as_usize();
    let r_values: Vec<usize> = cfg
        .get("rho_r_values")
        .as_arr()
        .iter()
        .map(JVal::as_usize)
        .collect();
    let trials_per_cell = cfg.get("rho_trials_per_curve_r").as_usize();

    // 3A: Exact Expander Mixing Lemma verification across all 16 Panel-2 curves x 2 graph families
    let mut eml_results = Vec::with_capacity(p2_curves.len() * 2);
    for (idx, item) in p2_curves.iter().enumerate() {
        let n = item.cfg.curve.n as usize;
        let g_s3 = build_abelian_sum_graph(n, &item.s3_shifts, true);
        eml_results.push(verify_eml_on_graph(&EmlTask {
            label: &item.cfg.label,
            graph_kind: "s3_relation",
            g: &g_s3,
            pts: &item.pts,
            p: item.cfg.curve.p,
            degree: 2 * item.s3_shifts.len(),
            lambda_star: item.s3_lam_star,
            pairs_per_family: pairs_per_fam,
            seed: base_seed ^ 0xE100 ^ ((idx as u64) * 0x101),
        }));

        let g_cay = build_abelian_cayley_graph(n, &item.cay_shifts);
        eml_results.push(verify_eml_on_graph(&EmlTask {
            label: &item.cfg.label,
            graph_kind: "cayley_r16",
            g: &g_cay,
            pts: &item.pts,
            p: item.cfg.curve.p,
            degree: 2 * item.cay_shifts.len(),
            lambda_star: item.cay_lam_star,
            pairs_per_family: pairs_per_fam,
            seed: base_seed ^ 0xE200 ^ ((idx as u64) * 0x101),
        }));
    }

    // 3B: Live verified 12..18b r-adding Pollard rho + exact Cayley spectral gap
    let mut rho_results = Vec::new();
    for (cidx, cval) in cfg.get("curves").as_arr().iter().enumerate() {
        let label = cval.get("label").as_str().to_string();
        let bits = cval.get("bits").as_usize();
        let p = cval.get("p").as_u64();
        let a = cval.get("a").as_u64();
        let b = cval.get("b").as_u64();
        let n = cval.get("n_prime").as_u64();
        let gx = cval.get("gx").as_u64();
        let gy = cval.get("gy").as_u64();
        let curve = Curve {
            p,
            a,
            b,
            n,
            gen: Point::Affine(gx, gy),
        };
        assert!(curve.is_on_curve(curve.gen));
        assert_eq!(curve.mul(n, curve.gen), Point::Inf);

        let floor = (PI * (n as f64) / 2.0).sqrt();

        for &r in &r_values {
            // Exact Abelian Cayley spectral gap averaged over 4 shift draws for this (N, r)
            // (1 exact DFT draw at 18b keeps total runtime well under 2 s!)
            let mut s_rng = SplitMix64::new(
                base_seed ^ 0xF100 ^ ((cidx as u64 + 1) * 0x5555) ^ ((r as u64) * 0x3333),
            );
            let shifts = sample_unique_shifts(n as usize, r, &mut s_rng);
            let spec = exact_abelian_cayley_spectrum(n as usize, &shifts, false);

            let mut verified = 0usize;
            let mut sum_steps = 0.0f64;
            let mut t_rng = SplitMix64::new(
                base_seed ^ 0xF200 ^ ((cidx as u64 + 1) * 0x7777) ^ ((r as u64) * 0x9999),
            );
            for trial in 0..trials_per_cell {
                let k_true = 2 + (t_rng.next_u64() % (n - 3));
                let q = curve.mul(k_true, curve.gen);
                let (k_rec, steps) = solve_r_adding_rho(
                    &curve,
                    q,
                    r,
                    base_seed
                        ^ 0xF300
                        ^ ((cidx as u64 + 1) << 20)
                        ^ ((r as u64) << 10)
                        ^ (trial as u64),
                );
                let check = curve.mul(k_rec, curve.gen);
                if check == q && k_rec == k_true {
                    verified += 1;
                }
                sum_steps += steps as f64;
            }
            let mean_steps = sum_steps / (trials_per_cell as f64);
            rho_results.push(RhoCellRes {
                label: label.clone(),
                bits,
                n: n as usize,
                r,
                trials: trials_per_cell,
                verified,
                cayley_lambda2: spec.lambda2,
                cayley_spectral_gap: spec.spectral_gap,
                mean_steps,
                birthday_floor: floor,
                teske_ratio: mean_steps / floor,
            });
        }
    }

    (eml_results, rho_results)
}

// ---------------------------------------------------------------------------
// JSON serialization & CLI entrypoint
// ---------------------------------------------------------------------------

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let t0 = Instant::now();
    let raw = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let seeds = JsonParser::new(&raw).parse_val();

    let (p1_cyc, p1_coset) = run_panel1(seeds.get("panel1_positive_controls"));
    let p2 = run_panel2(seeds.get("panel2_spectral_gap_and_coordinate_graphs"));
    let (p3_eml, p3_rho) = run_panel3(
        seeds.get("panel3_eml_and_pollard_rho"),
        &p2.eml_inputs,
    );

    // Aggregate summary statistics & falsifier checks
    let p1_cyc_all_exact = p1_cyc
        .iter()
        .all(|c| c.circular_corr >= 0.999999 && (c.cyclic_order_accuracy - 1.0).abs() < 1e-12 && c.lambda2_abs_err < 1e-7);
    let p1_coset_all_exact = p1_coset
        .iter()
        .all(|c| (c.coset_accuracy - 1.0).abs() < 1e-12 && c.cheeger_h < 0.12 && c.lambda2 > 0.85);

    // Panel 2A summary by r
    let r_vals = [2usize, 4, 8, 16, 32];
    let mut p2_by_r: Vec<(usize, f64, f64, f64, f64, f64)> = Vec::new();
    for &r in &r_vals {
        let sub: Vec<&CayleyCurveRRes> = p2.cayley_cells.iter().filter(|x| x.r == r).collect();
        let cnt = sub.len() as f64;
        let m_lam2 = sub.iter().map(|x| x.lambda2).sum::<f64>() / cnt;
        let m_lstar = sub.iter().map(|x| x.lambda_star).sum::<f64>() / cnt;
        let m_gap = sub.iter().map(|x| x.spectral_gap).sum::<f64>() / cnt;
        let m_tmix = sub.iter().map(|x| x.t_mix_quarter as f64).sum::<f64>() / cnt;
        let ram = sub[0].ramanujan_bound;
        p2_by_r.push((r, m_lam2, m_lstar, m_gap, m_tmix, ram));
    }
    let p2_monotone_lam2 = p2_by_r.windows(2).all(|w| w[0].1 > w[1].1);
    let p2_monotone_tmix = p2_by_r.windows(2).all(|w| w[0].4 > w[1].4);
    let p2_max_cayley_lanczos_err = p2
        .cayley_cells
        .iter()
        .filter_map(|x| x.lanczos_crosscheck_err)
        .fold(0.0f64, f64::max);
    let p2_max_s3_dft_err = p2
        .coord_curves
        .iter()
        .map(|x| x.s3_dft_err)
        .fold(0.0f64, f64::max);

    // Panel 2B/2C cohort statistics across 16 curves
    let n_c = p2.coord_curves.len() as f64;
    let s3_mean_lam2 = p2.coord_curves.iter().map(|c| c.s3_lambda2).sum::<f64>() / n_c;
    let s3_mean_h = p2.coord_curves.iter().map(|c| c.s3_cheeger_h).sum::<f64>() / n_c;
    let s3_ab_lam2_cohort_z =
        p2.coord_curves.iter().map(|c| c.s3_abelian_null_lam2_z).sum::<f64>() / n_c.sqrt();
    let s3_ab_h_cohort_z =
        p2.coord_curves.iter().map(|c| c.s3_abelian_null_h_z).sum::<f64>() / n_c.sqrt();
    let s3_er_mean_lam2 = p2.coord_curves.iter().map(|c| c.s3_er_null_lam2_mean).sum::<f64>() / n_c;
    let s3_er_mean_h = p2.coord_curves.iter().map(|c| c.s3_er_null_h_mean).sum::<f64>() / n_c;

    // Leakage averages & cohort Z-scores (comparing mean AUC against 0.5 using exact Mann-Whitney variance 1/(3N) per curve)
    let cohort_auc_z = |vals: &[f64], ns: &[usize]| -> (f64, f64) {
        let mean_auc = vals.iter().sum::<f64>() / (vals.len() as f64);
        // Under null, Var(AUC_i) = (N_i + 1) / (12 * (N_i/2) * (N_i/2)) ~ 1 / (3 * N_i)
        let sum_var: f64 = ns.iter().map(|&ni| 1.0 / (3.0 * (ni as f64))).sum();
        let se_mean = sum_var.sqrt() / (vals.len() as f64);
        let z = (mean_auc - 0.5) / se_mean;
        (mean_auc, z)
    };
    let ns_vec: Vec<usize> = p2.coord_curves.iter().map(|c| c.n).collect();
    let s3_corr_mean = p2.coord_curves.iter().map(|c| c.s3_leak.abs_corr_cos_k).sum::<f64>() / n_c;
    let (s3_auc_half_m, s3_auc_half_z) = cohort_auc_z(
        &p2.coord_curves.iter().map(|c| c.s3_leak.auc_half).collect::<Vec<_>>(),
        &ns_vec,
    );
    let (s3_auc_lsb_m, s3_auc_lsb_z) = cohort_auc_z(
        &p2.coord_curves.iter().map(|c| c.s3_leak.auc_lsb).collect::<Vec<_>>(),
        &ns_vec,
    );
    let (s3_auc_mod3_m, s3_auc_mod3_z) = cohort_auc_z(
        &p2.coord_curves.iter().map(|c| c.s3_leak.auc_mod3).collect::<Vec<_>>(),
        &ns_vec,
    );

    let gx_mean_lam2 = p2.coord_curves.iter().map(|c| c.gx_lambda2).sum::<f64>() / n_c;
    let gx_mean_h = p2.coord_curves.iter().map(|c| c.gx_cheeger_h).sum::<f64>() / n_c;
    let gx_mean_corr_x = p2.coord_curves.iter().map(|c| c.gx_corr_x).sum::<f64>() / n_c;
    let gx_corr_mean = p2.coord_curves.iter().map(|c| c.gx_leak.abs_corr_cos_k).sum::<f64>() / n_c;
    let (gx_auc_half_m, gx_auc_half_z) = cohort_auc_z(
        &p2.coord_curves.iter().map(|c| c.gx_leak.auc_half).collect::<Vec<_>>(),
        &ns_vec,
    );
    let (gx_auc_lsb_m, gx_auc_lsb_z) = cohort_auc_z(
        &p2.coord_curves.iter().map(|c| c.gx_leak.auc_lsb).collect::<Vec<_>>(),
        &ns_vec,
    );
    let (gx_auc_mod3_m, gx_auc_mod3_z) = cohort_auc_z(
        &p2.coord_curves.iter().map(|c| c.gx_leak.auc_mod3).collect::<Vec<_>>(),
        &ns_vec,
    );
    let er_corr_ref = p2.coord_curves.iter().map(|c| c.er_leak_corr_mean).sum::<f64>() / n_c;

    let max_abs_cohort_z = [
        s3_ab_lam2_cohort_z,
        s3_ab_h_cohort_z,
        s3_auc_half_z,
        s3_auc_lsb_z,
        s3_auc_mod3_z,
        gx_auc_half_z,
        gx_auc_lsb_z,
        gx_auc_mod3_z,
    ]
    .iter()
    .map(|z| z.abs())
    .fold(0.0f64, f64::max);

    // Panel 3A EML summary
    let eml_total_pairs: usize = p3_eml.iter().map(|e| e.pairs_tested).sum();
    let eml_total_viol: usize = p3_eml.iter().map(|e| e.violations).sum();
    let eml_total_tight_viol: usize = p3_eml.iter().map(|e| e.tight_violations).sum();
    let eml_max_ratio_std = p3_eml.iter().map(|e| e.max_ratio_std).fold(0.0f64, f64::max);
    let eml_max_ratio_tight = p3_eml.iter().map(|e| e.max_ratio_tight).fold(0.0f64, f64::max);

    // Panel 3B Pollard rho summary by r
    let rho_total_trials: usize = p3_rho.iter().map(|x| x.trials).sum();
    let rho_total_verified: usize = p3_rho.iter().map(|x| x.verified).sum();
    let mut rho_by_r: Vec<(usize, f64, f64, f64, f64)> = Vec::new();
    for &r in &r_vals {
        let sub: Vec<&RhoCellRes> = p3_rho.iter().filter(|x| x.r == r).collect();
        let cnt = sub.len() as f64;
        let m_gap = sub.iter().map(|x| x.cayley_spectral_gap).sum::<f64>() / cnt;
        let m_teske = sub.iter().map(|x| x.teske_ratio).sum::<f64>() / cnt;
        let m_lam2 = sub.iter().map(|x| x.cayley_lambda2).sum::<f64>() / cnt;
        let xs: Vec<f64> = sub.iter().map(|x| (x.n as f64).log2()).collect();
        let ys: Vec<f64> = sub.iter().map(|x| x.mean_steps.log2()).collect();
        let slope = ols_slope(&xs, &ys);
        rho_by_r.push((r, m_lam2, m_gap, m_teske, slope));
    }
    let rho_monotone_teske = rho_by_r.windows(2).all(|w| w[0].3 > w[1].3);
    let r2_teske = rho_by_r[0].3;
    let r32_teske = rho_by_r[4].3;
    let r32_slope = rho_by_r[4].4;

    let falsifier_triggered = !p1_cyc_all_exact
        || !p1_coset_all_exact
        || !p2_monotone_lam2
        || !p2_monotone_tmix
        || p2_max_cayley_lanczos_err >= 1e-6
        || p2_max_s3_dft_err >= 1e-6
        || max_abs_cohort_z >= 3.0
        || eml_total_viol > 0
        || eml_total_tight_viol > 0
        || rho_total_verified != rho_total_trials
        || r32_slope < 0.42
        || r32_teske < 0.80
        || r2_teske <= r32_teske;

    let elapsed_s = t0.elapsed().as_secs_f64();

    // Emit clean JSON report
    let mut out = String::with_capacity(64 * 1024);
    out.push_str("{\n");
    out.push_str("  \"experiment\": \"PRIME-CAYLEY-EXPANDER-SPECTRAL-GAP-20261225\",\n");
    out.push_str("  \"spec_id\": \"EXP-PCES-001\",\n");
    out.push_str("  \"wave\": \"69A\",\n");
    out.push_str(&format!("  \"elapsed_s\": {},\n", f64_json(elapsed_s)));
    out.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));

    // Panel 1
    out.push_str("  \"panel1\": {\n");
    out.push_str(&format!("    \"cycle_controls_all_exact\": {p1_cyc_all_exact},\n"));
    out.push_str(&format!("    \"coset_controls_all_exact\": {p1_coset_all_exact},\n"));
    out.push_str("    \"cycle_controls\": [\n");
    for (idx, c) in p1_cyc.iter().enumerate() {
        let comma = if idx + 1 < p1_cyc.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"label\": {}, \"bits\": {}, \"n\": {}, \"exact_lambda2\": {}, \"lanczos_lambda2\": {}, \"lambda2_abs_err\": {}, \"spectral_gap\": {}, \"gap_times_n2\": {}, \"circular_corr\": {}, \"cyclic_order_accuracy\": {}}}{comma}\n",
            j_esc(&c.label), c.bits, c.n, f64_json(c.exact_lambda2), f64_json(c.lanczos_lambda2),
            f64_json(c.lambda2_abs_err), f64_json(c.spectral_gap), f64_json(c.gap_times_n2),
            f64_json(c.circular_corr), f64_json(c.cyclic_order_accuracy)
        ));
    }
    out.push_str("    ],\n");
    out.push_str("    \"coset_controls\": [\n");
    for (idx, c) in p1_coset.iter().enumerate() {
        let comma = if idx + 1 < p1_coset.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"label\": {}, \"p\": {}, \"n\": {}, \"cosets\": {}, \"d_in\": {}, \"d_out\": {}, \"lambda2\": {}, \"lambda3\": {}, \"cheeger_h\": {}, \"coset_accuracy\": {}}}{comma}\n",
            j_esc(&c.label), c.p, c.n, c.cosets, c.d_in, c.d_out, f64_json(c.lambda2),
            f64_json(c.lambda3), f64_json(c.cheeger_h), f64_json(c.coset_accuracy)
        ));
    }
    out.push_str("    ]\n  },\n");

    // Panel 2
    out.push_str("  \"panel2\": {\n");
    out.push_str(&format!("    \"num_curves\": {},\n", p2.coord_curves.len()));
    out.push_str(&format!("    \"cayley_monotone_lambda2\": {p2_monotone_lam2},\n"));
    out.push_str(&format!("    \"cayley_monotone_tmix\": {p2_monotone_tmix},\n"));
    out.push_str(&format!("    \"max_cayley_lanczos_err\": {},\n", f64_json(p2_max_cayley_lanczos_err)));
    out.push_str(&format!("    \"max_s3_dft_err\": {},\n", f64_json(p2_max_s3_dft_err)));
    out.push_str(&format!("    \"s3_mean_lambda2\": {},\n", f64_json(s3_mean_lam2)));
    out.push_str(&format!("    \"s3_mean_cheeger_h\": {},\n", f64_json(s3_mean_h)));
    out.push_str(&format!("    \"s3_abelian_null_lambda2_cohort_z\": {},\n", f64_json(s3_ab_lam2_cohort_z)));
    out.push_str(&format!("    \"s3_abelian_null_cheeger_cohort_z\": {},\n", f64_json(s3_ab_h_cohort_z)));
    out.push_str(&format!("    \"s3_er_null_mean_lambda2\": {},\n", f64_json(s3_er_mean_lam2)));
    out.push_str(&format!("    \"s3_er_null_mean_cheeger_h\": {},\n", f64_json(s3_er_mean_h)));
    out.push_str(&format!("    \"s3_leak_mean_abs_corr_cos_k\": {},\n", f64_json(s3_corr_mean)));
    out.push_str(&format!("    \"s3_leak_mean_auc_half\": {},\n", f64_json(s3_auc_half_m)));
    out.push_str(&format!("    \"s3_leak_z_auc_half\": {},\n", f64_json(s3_auc_half_z)));
    out.push_str(&format!("    \"s3_leak_mean_auc_lsb\": {},\n", f64_json(s3_auc_lsb_m)));
    out.push_str(&format!("    \"s3_leak_z_auc_lsb\": {},\n", f64_json(s3_auc_lsb_z)));
    out.push_str(&format!("    \"s3_leak_mean_auc_mod3\": {},\n", f64_json(s3_auc_mod3_m)));
    out.push_str(&format!("    \"s3_leak_z_auc_mod3\": {},\n", f64_json(s3_auc_mod3_z)));
    out.push_str(&format!("    \"gx_mean_lambda2\": {},\n", f64_json(gx_mean_lam2)));
    out.push_str(&format!("    \"gx_mean_cheeger_h\": {},\n", f64_json(gx_mean_h)));
    out.push_str(&format!("    \"gx_mean_abs_corr_x\": {},\n", f64_json(gx_mean_corr_x)));
    out.push_str(&format!("    \"gx_leak_mean_abs_corr_cos_k\": {},\n", f64_json(gx_corr_mean)));
    out.push_str(&format!("    \"gx_leak_mean_auc_half\": {},\n", f64_json(gx_auc_half_m)));
    out.push_str(&format!("    \"gx_leak_z_auc_half\": {},\n", f64_json(gx_auc_half_z)));
    out.push_str(&format!("    \"gx_leak_mean_auc_lsb\": {},\n", f64_json(gx_auc_lsb_m)));
    out.push_str(&format!("    \"gx_leak_z_auc_lsb\": {},\n", f64_json(gx_auc_lsb_z)));
    out.push_str(&format!("    \"gx_leak_mean_auc_mod3\": {},\n", f64_json(gx_auc_mod3_m)));
    out.push_str(&format!("    \"gx_leak_z_auc_mod3\": {},\n", f64_json(gx_auc_mod3_z)));
    out.push_str(&format!("    \"er_null_mean_abs_corr_cos_k\": {},\n", f64_json(er_corr_ref)));
    out.push_str(&format!("    \"max_abs_cohort_z\": {},\n", f64_json(max_abs_cohort_z)));

    out.push_str("    \"cayley_by_r\": [\n");
    for (idx, &(r, m_lam2, m_lstar, m_gap, m_tmix, ram)) in p2_by_r.iter().enumerate() {
        let comma = if idx + 1 < p2_by_r.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"r\": {}, \"degree\": {}, \"mean_lambda2\": {}, \"mean_lambda_star\": {}, \"mean_spectral_gap\": {}, \"mean_t_mix_quarter\": {}, \"ramanujan_bound\": {}}}{comma}\n",
            r, 2 * r, f64_json(m_lam2), f64_json(m_lstar), f64_json(m_gap), f64_json(m_tmix), f64_json(ram)
        ));
    }
    out.push_str("    ],\n");

    out.push_str("    \"cayley_cells\": [\n");
    for (idx, c) in p2.cayley_cells.iter().enumerate() {
        let comma = if idx + 1 < p2.cayley_cells.len() { "," } else { "" };
        let lerr = match c.lanczos_crosscheck_err {
            Some(v) => f64_json(v),
            None => "null".to_string(),
        };
        out.push_str(&format!(
            "      {{\"label\": {}, \"bits\": {}, \"n\": {}, \"r\": {}, \"degree\": {}, \"lambda2\": {}, \"lambda_star\": {}, \"spectral_gap\": {}, \"ramanujan_bound\": {}, \"ramanujan_ratio\": {}, \"t_mix_quarter\": {}, \"lanczos_crosscheck_err\": {}}}{comma}\n",
            j_esc(&c.label), c.bits, c.n, c.r, c.degree, f64_json(c.lambda2), f64_json(c.lambda_star),
            f64_json(c.spectral_gap), f64_json(c.ramanujan_bound), f64_json(c.ramanujan_ratio),
            c.t_mix_quarter, lerr
        ));
    }
    out.push_str("    ],\n");

    out.push_str("    \"coord_curves\": [\n");
    for (idx, c) in p2.coord_curves.iter().enumerate() {
        let comma = if idx + 1 < p2.coord_curves.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"label\": {}, \"bits\": {}, \"n\": {}, \"s3_degree\": {}, \"s3_lambda2\": {}, \"s3_lambda3\": {}, \"s3_lambda_star\": {}, \"s3_dft_err\": {}, \"s3_simple_lambda2\": {}, \"s3_cheeger_h\": {}, \"s3_abelian_null_lam2_mean\": {}, \"s3_abelian_null_lam2_std\": {}, \"s3_abelian_null_lam2_z\": {}, \"s3_abelian_null_h_mean\": {}, \"s3_abelian_null_h_std\": {}, \"s3_abelian_null_h_z\": {}, \"s3_er_null_lam2_mean\": {}, \"s3_er_null_lam2_std\": {}, \"s3_er_null_h_mean\": {}, \"s3_er_null_h_std\": {}, \"s3_corr_cos_k\": {}, \"s3_auc_half\": {}, \"s3_auc_lsb\": {}, \"s3_auc_mod3\": {}, \"gx_delta\": {}, \"gx_avg_deg\": {}, \"gx_lambda2\": {}, \"gx_cheeger_h\": {}, \"gx_corr_x\": {}, \"gx_corr_cos_k\": {}, \"gx_auc_half\": {}, \"gx_auc_lsb\": {}, \"gx_auc_mod3\": {}, \"er_corr_mean\": {}, \"er_corr_std\": {}, \"er_auc_std\": {}}}{comma}\n",
            j_esc(&c.label), c.bits, c.n, c.s3_degree, f64_json(c.s3_lambda2), f64_json(c.s3_lambda3),
            f64_json(c.s3_lambda_star), f64_json(c.s3_dft_err), f64_json(c.s3_simple_lambda2),
            f64_json(c.s3_cheeger_h), f64_json(c.s3_abelian_null_lam2_mean), f64_json(c.s3_abelian_null_lam2_std),
            f64_json(c.s3_abelian_null_lam2_z), f64_json(c.s3_abelian_null_h_mean), f64_json(c.s3_abelian_null_h_std),
            f64_json(c.s3_abelian_null_h_z), f64_json(c.s3_er_null_lam2_mean), f64_json(c.s3_er_null_lam2_std),
            f64_json(c.s3_er_null_h_mean), f64_json(c.s3_er_null_h_std), f64_json(c.s3_leak.abs_corr_cos_k),
            f64_json(c.s3_leak.auc_half), f64_json(c.s3_leak.auc_lsb), f64_json(c.s3_leak.auc_mod3),
            c.gx_delta, f64_json(c.gx_avg_deg), f64_json(c.gx_lambda2), f64_json(c.gx_cheeger_h),
            f64_json(c.gx_corr_x), f64_json(c.gx_leak.abs_corr_cos_k), f64_json(c.gx_leak.auc_half),
            f64_json(c.gx_leak.auc_lsb), f64_json(c.gx_leak.auc_mod3), f64_json(c.er_leak_corr_mean),
            f64_json(c.er_leak_corr_std), f64_json(c.er_leak_auc_std)
        ));
    }
    out.push_str("    ]\n  },\n");

    // Panel 3
    out.push_str("  \"panel3\": {\n");
    out.push_str(&format!("    \"eml_total_pairs\": {eml_total_pairs},\n"));
    out.push_str(&format!("    \"eml_total_violations\": {eml_total_viol},\n"));
    out.push_str(&format!("    \"eml_total_tight_violations\": {eml_total_tight_viol},\n"));
    out.push_str(&format!("    \"eml_max_ratio_std\": {},\n", f64_json(eml_max_ratio_std)));
    out.push_str(&format!("    \"eml_max_ratio_tight\": {},\n", f64_json(eml_max_ratio_tight)));
    out.push_str(&format!("    \"rho_total_trials\": {rho_total_trials},\n"));
    out.push_str(&format!("    \"rho_total_verified\": {rho_total_verified},\n"));
    out.push_str(&format!("    \"rho_monotone_teske\": {rho_monotone_teske},\n"));
    out.push_str(&format!("    \"rho_r2_teske_ratio\": {},\n", f64_json(r2_teske)));
    out.push_str(&format!("    \"rho_r32_teske_ratio\": {},\n", f64_json(r32_teske)));
    out.push_str(&format!("    \"rho_r32_ols_slope\": {},\n", f64_json(r32_slope)));

    out.push_str("    \"eml_graphs\": [\n");
    for (idx, e) in p3_eml.iter().enumerate() {
        let comma = if idx + 1 < p3_eml.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"label\": {}, \"graph_kind\": {}, \"n\": {}, \"degree\": {}, \"lambda_star\": {}, \"mu_star\": {}, \"pairs_tested\": {}, \"violations\": {}, \"tight_violations\": {}, \"max_ratio_std\": {}, \"max_ratio_tight\": {}}}{comma}\n",
            j_esc(&e.label), j_esc(&e.graph_kind), e.n, e.degree, f64_json(e.lambda_star),
            f64_json(e.mu_star), e.pairs_tested, e.violations, e.tight_violations,
            f64_json(e.max_ratio_std), f64_json(e.max_ratio_tight)
        ));
    }
    out.push_str("    ],\n");

    out.push_str("    \"rho_by_r\": [\n");
    for (idx, &(r, m_lam2, m_gap, m_teske, slope)) in rho_by_r.iter().enumerate() {
        let comma = if idx + 1 < rho_by_r.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"r\": {}, \"mean_cayley_lambda2\": {}, \"mean_cayley_spectral_gap\": {}, \"mean_teske_ratio\": {}, \"ols_log2_slope\": {}}}{comma}\n",
            r, f64_json(m_lam2), f64_json(m_gap), f64_json(m_teske), f64_json(slope)
        ));
    }
    out.push_str("    ],\n");

    out.push_str("    \"rho_cells\": [\n");
    for (idx, r) in p3_rho.iter().enumerate() {
        let comma = if idx + 1 < p3_rho.len() { "," } else { "" };
        out.push_str(&format!(
            "      {{\"label\": {}, \"bits\": {}, \"n\": {}, \"r\": {}, \"trials\": {}, \"verified\": {}, \"cayley_lambda2\": {}, \"cayley_spectral_gap\": {}, \"mean_steps\": {}, \"birthday_floor\": {}, \"teske_ratio\": {}}}{comma}\n",
            j_esc(&r.label), r.bits, r.n, r.r, r.trials, r.verified, f64_json(r.cayley_lambda2),
            f64_json(r.cayley_spectral_gap), f64_json(r.mean_steps), f64_json(r.birthday_floor),
            f64_json(r.teske_ratio)
        ));
    }
    out.push_str("    ]\n  }\n");
    out.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output parent dir");
        }
    }
    fs::write(&out_path, &out).expect("write results JSON");

    eprintln!(
        "DONE Wave 69A in {:.3}s | falsifier={} | P1 cyc={} coset={} | P2 max|Z|={:.3} | P3 EML viol={}/{} rho={}/{} r2={:.3}x r32={:.3}x slope={:.4}",
        elapsed_s, falsifier_triggered, p1_cyc_all_exact, p1_coset_all_exact, max_abs_cohort_z,
        eml_total_viol, eml_total_pairs, rho_total_verified, rho_total_trials, r2_teske, r32_teske, r32_slope
    );
    assert!(!falsifier_triggered, "falsifier triggered!");
}

// ---------------------------------------------------------------------------
// Unit tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spectral::jacobi_symmetric_eigen;

    #[test]
    fn test_ec_group_law_and_order() {
        let c = Curve {
            p: 521,
            a: 1,
            b: 12,
            n: 541,
            gen: Point::Affine(2, 148),
        };
        assert!(c.is_on_curve(c.gen));
        let pts = c.enumerate_table();
        assert_eq!(pts.len(), 541);
        assert_eq!(c.mul(123, c.gen), pts[123]);
        assert_eq!(c.add(pts[123], pts[418]), Point::Inf);
    }

    #[test]
    fn test_jacobi_eigen_exact() {
        let a = vec![
            vec![4.0, 1.0, 0.0],
            vec![1.0, 4.0, 1.0],
            vec![0.0, 1.0, 4.0],
        ];
        let (vals, _) = jacobi_symmetric_eigen(a);
        assert!((vals[0] - (4.0 + 2.0f64.sqrt())).abs() < 1e-12);
        assert!((vals[1] - 4.0).abs() < 1e-12);
        assert!((vals[2] - (4.0 - 2.0f64.sqrt())).abs() < 1e-12);
    }

    #[test]
    fn test_cycle_fiedler_exact_recovery() {
        let n = 101;
        let (g, perm) = build_scrambled_cycle(n, 42);
        let r1 = deflated_lanczos(&g, 64, 16, &[], 101);
        let r2 = deflated_lanczos(&g, 64, 16, std::slice::from_ref(&r1.v2), 202);
        let exact = (2.0 * PI / (n as f64)).cos();
        assert!((r1.lambda2 - exact).abs() < 1e-9);
        let theta: Vec<f64> = r1.v2.iter().zip(r2.v2.iter()).map(|(&x, &y)| y.atan2(x)).collect();
        let phi: Vec<f64> = perm.iter().map(|&k| 2.0 * PI * (k as f64) / (n as f64)).collect();
        assert!(abs_circular_corr(&theta, &phi) > 0.999999);
    }

    #[test]
    fn test_planted_coset_recovery() {
        let (g, perm) = build_planted_coset_graph(200, 2, 16, 1, 777);
        let r = deflated_lanczos(&g, 64, 1, &[], 888);
        let h = cheeger_sweep(&g, &r.v2);
        assert!(h < 0.12);
        let pred: Vec<usize> = r.v2.iter().map(|&x| usize::from(x >= 0.0)).collect();
        let truth: Vec<usize> = perm.iter().map(|&k| k % 2).collect();
        assert!((best_label_perm_accuracy(&pred, &truth, 2) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn test_cayley_dft_vs_lanczos_and_eml() {
        let n = 269;
        let mut rng = SplitMix64::new(12345);
        let shifts = sample_unique_shifts(n, 8, &mut rng);
        let spec = exact_abelian_cayley_spectrum(n, &shifts, true);
        let g = build_abelian_cayley_graph(n, &shifts);
        let lres = deflated_lanczos(&g, 80, 1, &[], 54321);
        assert!((lres.lambda_star - spec.lambda_star).abs() < 1e-7);
        assert!(spec.t_mix_quarter > 0 && spec.t_mix_quarter < 100);

        // Verify EML on 64 random pairs
        let c = Curve {
            p: 263,
            a: 1,
            b: 25,
            n: 269,
            gen: Point::Affine(1, 69),
        };
        let pts = c.enumerate_table();
        let eml = verify_eml_on_graph(&EmlTask {
            label: "t",
            graph_kind: "cay",
            g: &g,
            pts: &pts,
            p: 263,
            degree: 16,
            lambda_star: spec.lambda_star,
            pairs_per_family: 32,
            seed: 999,
        });
        assert_eq!(eml.violations, 0);
        assert_eq!(eml.tight_violations, 0);
    }

    #[test]
    fn test_pollard_rho_verified_solve() {
        let c = Curve {
            p: 2053,
            a: 1,
            b: 3,
            n: 2131,
            gen: Point::Affine(2, 157),
        };
        let k_true = 1337;
        let q = c.mul(k_true, c.gen);
        let (k_rec, steps) = solve_r_adding_rho(&c, q, 16, 4242);
        assert_eq!(k_rec, k_true);
        assert_eq!(c.mul(k_rec, c.gen), q);
        assert!(steps > 0);
    }

    #[test]
    fn test_roc_auc_exact() {
        let scores = vec![0.1, 0.2, 0.8, 0.9];
        let labels = vec![false, false, true, true];
        assert!((roc_auc(&scores, &labels) - 1.0).abs() < 1e-12);
        let rev_labels = vec![true, true, false, false];
        assert!(roc_auc(&scores, &rev_labels).abs() < 1e-12);
    }
}
