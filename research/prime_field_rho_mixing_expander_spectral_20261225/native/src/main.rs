#![forbid(unsafe_code)]

use prime_rho_mixing_spectral::{
    analyze_cayley_cell, exact_cayley_lam2, mod_add, mod_mul, ols_log_log,
    optimize_ramanujan_multipliers, sample_distinct_steps, solve_classic_3branch_floyd,
    solve_teske_brent, solve_teske_dp, solve_teske_floyd, solve_teske_nivasch, summarize,
    trig_tables, welch_z, Curve, OlsFit, SolveOutcome, StepTable, SummaryStats,
};
use std::collections::HashMap;
use std::env;
use std::f64::consts::PI;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Minimal Zero-Dependency JSON Parser (strictly for SEEDS.json)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
enum JsonVal {
    Null,
    Bool,
    Num(f64),
    Int(u64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(HashMap<String, JsonVal>),
}

impl JsonVal {
    fn as_obj(&self) -> &HashMap<String, JsonVal> {
        match self {
            JsonVal::Obj(m) => m,
            _ => panic!("expected JSON object"),
        }
    }
    fn as_arr(&self) -> &[JsonVal] {
        match self {
            JsonVal::Arr(a) => a,
            _ => panic!("expected JSON array"),
        }
    }
    fn as_str(&self) -> &str {
        match self {
            JsonVal::Str(s) => s,
            _ => panic!("expected JSON string"),
        }
    }
    fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Int(v) => *v,
            JsonVal::Num(f) => *f as u64,
            _ => panic!("expected JSON integer"),
        }
    }
}

struct JsonParser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> JsonParser<'a> {
    fn new(s: &'a str) -> Self {
        Self {
            bytes: s.as_bytes(),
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
    fn expect(&mut self, b: u8) {
        self.skip_ws();
        assert_eq!(self.bytes[self.pos], b, "unexpected byte at {}", self.pos);
        self.pos += 1;
    }
    fn parse_str(&mut self) -> String {
        self.expect(b'"');
        let mut out = String::new();
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            self.pos += 1;
            if b == b'"' {
                return out;
            }
            if b == b'\\' {
                let esc = self.bytes[self.pos];
                self.pos += 1;
                match esc {
                    b'"' => out.push('"'),
                    b'\\' => out.push('\\'),
                    b'/' => out.push('/'),
                    b'n' => out.push('\n'),
                    b'r' => out.push('\r'),
                    b't' => out.push('\t'),
                    _ => out.push(esc as char),
                }
            } else {
                out.push(b as char);
            }
        }
        panic!("unterminated string");
    }
    fn parse_num(&mut self) -> JsonVal {
        self.skip_ws();
        let start = self.pos;
        let mut is_float = false;
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            if b.is_ascii_digit() || b == b'-' || b == b'+' || b == b'.' || b == b'e' || b == b'E' {
                if b == b'.' || b == b'e' || b == b'E' || b == b'-' {
                    is_float = true;
                }
                self.pos += 1;
            } else {
                break;
            }
        }
        let slice = std::str::from_utf8(&self.bytes[start..self.pos]).unwrap();
        if !is_float {
            if let Ok(v) = slice.parse::<u64>() {
                return JsonVal::Int(v);
            }
        }
        JsonVal::Num(slice.parse::<f64>().unwrap())
    }
    fn parse_val(&mut self) -> JsonVal {
        match self.peek() {
            b'{' => {
                self.pos += 1;
                let mut m = HashMap::new();
                if self.peek() == b'}' {
                    self.pos += 1;
                    return JsonVal::Obj(m);
                }
                loop {
                    let k = self.parse_str();
                    self.expect(b':');
                    let v = self.parse_val();
                    m.insert(k, v);
                    if self.peek() == b',' {
                        self.pos += 1;
                    } else {
                        self.expect(b'}');
                        break;
                    }
                }
                JsonVal::Obj(m)
            }
            b'[' => {
                self.pos += 1;
                let mut a = Vec::new();
                if self.peek() == b']' {
                    self.pos += 1;
                    return JsonVal::Arr(a);
                }
                loop {
                    a.push(self.parse_val());
                    if self.peek() == b',' {
                        self.pos += 1;
                    } else {
                        self.expect(b']');
                        break;
                    }
                }
                JsonVal::Arr(a)
            }
            b'"' => JsonVal::Str(self.parse_str()),
            b't' => {
                self.pos += 4;
                JsonVal::Bool
            }
            b'f' => {
                self.pos += 5;
                JsonVal::Bool
            }
            b'n' => {
                self.pos += 4;
                JsonVal::Null
            }
            _ => self.parse_num(),
        }
    }
}

struct TargetSeed {
    seed_idx: u64,
    k: u64,
    seed: u64,
}

fn parse_curve(obj: &HashMap<String, JsonVal>) -> Curve {
    Curve {
        id: obj["id"].as_str().to_string(),
        p: obj["p"].as_u64(),
        a: obj["a"].as_u64(),
        b: obj["b"].as_u64(),
        n: obj["n"].as_u64(),
        bits: obj["bits"].as_u64() as u32,
        gx: obj["gx"].as_u64(),
        gy: obj["gy"].as_u64(),
        j: obj["j"].as_u64(),
    }
}

fn parse_targets(obj: &HashMap<String, JsonVal>) -> Vec<TargetSeed> {
    obj["targets"]
        .as_arr()
        .iter()
        .map(|t| {
            let m = t.as_obj();
            TargetSeed {
                seed_idx: m["seed_idx"].as_u64(),
                k: m["k"].as_u64(),
                seed: m["seed"].as_u64(),
            }
        })
        .collect()
}

fn fmt_stats(s: &SummaryStats) -> String {
    format!(
        "{{\"n\":{},\"mean\":{:.6},\"std\":{:.6},\"median\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6}}}",
        s.n, s.mean, s.std, s.median, s.ci_low, s.ci_high
    )
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6}}}",
        o.slope, o.intercept, o.r2, o.ci_low, o.ci_high
    )
}

#[derive(Default)]
struct AlgoCollector {
    c_walk: Vec<f64>,
    c_total: Vec<f64>,
    setup_ops: Vec<f64>,
    ns_list: Vec<f64>,
    ops_list: Vec<f64>,
    walk_list: Vec<f64>,
    ram_bytes: Vec<usize>,
    verified: usize,
    total: usize,
    censored: usize,
    escapes: u64,
    wall_ms: f64,
}

impl AlgoCollector {
    fn record(&mut self, n: u64, out: &SolveOutcome, dt_ms: f64) {
        let sq = (n as f64).sqrt();
        self.total += 1;
        if out.verified {
            self.verified += 1;
        }
        if out.censored {
            self.censored += 1;
        }
        self.escapes += out.escapes;
        self.c_walk.push((out.walk_coll_steps as f64) / sq);
        self.c_total.push((out.total_ops as f64) / sq);
        self.setup_ops.push(out.setup_ops as f64);
        self.ns_list.push(n as f64);
        self.ops_list.push(out.total_ops as f64);
        self.walk_list.push(out.walk_coll_steps as f64);
        self.ram_bytes.push(out.peak_ram_bytes);
        self.wall_ms += dt_ms;
    }
}

fn main() {
    let t_start = Instant::now();
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(PathBuf::from(&args[i]));
            }
            "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            other => panic!("unknown arg: {}", other),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("--seeds required");
    let out_path = out_path.expect("--out required");

    let raw = fs::read_to_string(&seeds_path).expect("failed reading SEEDS.json");
    let root = JsonParser::new(&raw).parse_val();
    let root_obj = root.as_obj();

    let r_values: Vec<usize> = root_obj["panel1_r_values"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as usize)
        .collect();

    let mut p1_curves = Vec::new();
    let mut p1_seeds = Vec::new();
    for item in root_obj["panel1_curves"].as_arr() {
        let m = item.as_obj();
        let c = parse_curve(m);
        c.verify_curve().expect("Panel 1 curve verification failed");
        p1_curves.push(c);
        p1_seeds.push(m["seed"].as_u64());
    }

    let mut p2_curves = Vec::new();
    let mut p2_targets = Vec::new();
    for item in root_obj["panel2_curves"].as_arr() {
        let m = item.as_obj();
        let c = parse_curve(m);
        c.verify_curve().expect("Panel 2 curve verification failed");
        p2_curves.push(c);
        p2_targets.push(parse_targets(m));
    }

    let mut p3_curves = Vec::new();
    let mut p3_targets = Vec::new();
    for item in root_obj["panel3_curves"].as_arr() {
        let m = item.as_obj();
        let c = parse_curve(m);
        c.verify_curve().expect("Panel 3 curve verification failed");
        p3_curves.push(c);
        p3_targets.push(parse_targets(m));
    }

    // -----------------------------------------------------------------------
    // Panel 1: Exact Cayley-Graph Spectrum, Parseval, Welch/Alon-Boppana & TV
    // -----------------------------------------------------------------------
    let t_p1 = Instant::now();
    let mut p1_cells = Vec::new();
    let mut p1_degraded = Vec::new();
    for (ci, curve) in p1_curves.iter().enumerate() {
        let n = curve.n as usize;
        let (cos_t, sin_t) = trig_tables(n);
        for &r in &r_values {
            let steps = sample_distinct_steps(n, r, p1_seeds[ci] ^ ((r as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
            let cell = analyze_cayley_cell(curve, r, &steps, false, &cos_t, &sin_t);
            assert!(cell.parseval_err < 1e-9, "Parseval violation on {}", curve.id);
            assert!(cell.welch_margin >= -1e-12, "Welch violation on {}", curve.id);
            p1_cells.push(cell);
        }
        // Degraded consecutive-step {1, 2, 3} control
        let deg_cell = analyze_cayley_cell(curve, 3, &[1, 2, 3], true, &cos_t, &sin_t);
        p1_degraded.push(deg_cell);
    }
    let p1_wall_ms = t_p1.elapsed().as_secs_f64() * 1000.0;

    let p1_max_parseval_err = p1_cells.iter().map(|c| c.parseval_err).fold(0.0f64, f64::max);
    let p1_parseval_pass = p1_cells.iter().filter(|c| c.parseval_err < 1e-9).count();
    let p1_welch_violations = p1_cells.iter().filter(|c| c.welch_margin < -1e-12).count();
    let p1_min_welch_margin = p1_cells.iter().map(|c| c.welch_margin).fold(f64::INFINITY, f64::min);

    let mut p1_by_r_json = Vec::new();
    let mut r3_mean_tv = 0.0f64;
    let mut r20_mean_tv = 0.0f64;
    let mut r3_mean_gap = 0.0f64;
    let mut r20_mean_gap = 0.0f64;
    let mut r64_mean_gap = 0.0f64;
    let mut r16_max_tv_ratio = 0.0f64;
    for &r in &r_values {
        let sub: Vec<_> = p1_cells.iter().filter(|c| c.r == r).collect();
        let cnt = sub.len() as f64;
        let mean_lam2 = sub.iter().map(|c| c.lam2).sum::<f64>() / cnt;
        let mean_welch = sub.iter().map(|c| c.welch_lb).sum::<f64>() / cnt;
        let mean_gap = sub.iter().map(|c| c.spectral_gap).sum::<f64>() / cnt;
        let mean_t_l2 = sub.iter().map(|c| c.t_mix_l2 as f64).sum::<f64>() / cnt;
        let mean_t_tv = sub.iter().map(|c| c.t_mix_tv as f64).sum::<f64>() / cnt;
        let mean_tv_sq = sub.iter().map(|c| c.tv_ratio_to_sqrt_n).sum::<f64>() / cnt;
        let max_tv_sq = sub.iter().map(|c| c.tv_ratio_to_sqrt_n).fold(0.0f64, f64::max);
        let max_perr = sub.iter().map(|c| c.parseval_err).fold(0.0f64, f64::max);
        if r == 3 {
            r3_mean_tv = mean_t_tv;
            r3_mean_gap = mean_gap;
        }
        if r == 16 {
            r16_max_tv_ratio = max_tv_sq;
        }
        if r == 20 {
            r20_mean_tv = mean_t_tv;
            r20_mean_gap = mean_gap;
        }
        if r == 64 {
            r64_mean_gap = mean_gap;
        }
        p1_by_r_json.push(format!(
            "{{\"r\":{},\"cells\":{},\"mean_lam2\":{:.6},\"mean_welch_lb\":{:.6},\"mean_spectral_gap\":{:.6},\"mean_t_mix_l2\":{:.3},\"mean_t_mix_tv\":{:.3},\"mean_tv_over_sqrt_n\":{:.6},\"max_tv_over_sqrt_n\":{:.6},\"max_parseval_err\":{:.3e}}}",
            r, sub.len(), mean_lam2, mean_welch, mean_gap, mean_t_l2, mean_t_tv, mean_tv_sq, max_tv_sq, max_perr
        ));
    }
    let tv_collapse_r3_to_r20 = r3_mean_tv / r20_mean_tv;
    let deg_mean_gap =
        p1_degraded.iter().map(|c| c.spectral_gap).sum::<f64>() / (p1_degraded.len() as f64);

    // -----------------------------------------------------------------------
    // Panel 2: Live Constant-Factor Engineering Hierarchy (24 curves x 12 seeds)
    // -----------------------------------------------------------------------
    let t_p2 = Instant::now();
    let p2_names = [
        "classic_3branch_floyd",
        "teske_r20_floyd",
        "teske_r20_brent",
        "teske_r20_nivasch",
        "teske_r20_dp",
        "teske_r20_neg_dp",
    ];
    let mut p2_cols: Vec<AlgoCollector> = (0..p2_names.len()).map(|_| AlgoCollector::default()).collect();

    for (ci, curve) in p2_curves.iter().enumerate() {
        let g = curve.generator();
        for tgt in &p2_targets[ci] {
            let q = curve.ec_mul(tgt.k, g);
            let tab20 = StepTable::random_r_adding(curve, q, 20, tgt.seed ^ 0x1111_2222_3333_4444);

            let t0 = Instant::now();
            let o0 = solve_classic_3branch_floyd(curve, q, tgt.seed ^ 0x101);
            p2_cols[0].record(curve.n, &o0, t0.elapsed().as_secs_f64() * 1000.0);

            let t1 = Instant::now();
            let o1 = solve_teske_floyd(curve, q, &tab20, tgt.seed ^ 0x202);
            p2_cols[1].record(curve.n, &o1, t1.elapsed().as_secs_f64() * 1000.0);

            let t2 = Instant::now();
            let o2 = solve_teske_brent(curve, q, &tab20, tgt.seed ^ 0x303);
            p2_cols[2].record(curve.n, &o2, t2.elapsed().as_secs_f64() * 1000.0);

            let t3 = Instant::now();
            let o3 = solve_teske_nivasch(curve, q, &tab20, tgt.seed ^ 0x404);
            p2_cols[3].record(curve.n, &o3, t3.elapsed().as_secs_f64() * 1000.0);

            let t4 = Instant::now();
            let o4 = solve_teske_dp(curve, q, &tab20, tgt.seed ^ 0x505, false, false);
            p2_cols[4].record(curve.n, &o4, t4.elapsed().as_secs_f64() * 1000.0);

            let t5 = Instant::now();
            let o5 = solve_teske_dp(curve, q, &tab20, tgt.seed ^ 0x606, true, false);
            p2_cols[5].record(curve.n, &o5, t5.elapsed().as_secs_f64() * 1000.0);

            for (ai, o) in [&o0, &o1, &o2, &o3, &o4, &o5].iter().enumerate() {
                assert!(
                    o.verified && o.k_rec == tgt.k,
                    "Panel 2 solve failed on {} seed {} algo {}",
                    curve.id,
                    tgt.seed_idx,
                    p2_names[ai]
                );
            }
        }
    }
    let p2_wall_ms = t_p2.elapsed().as_secs_f64() * 1000.0;

    let mut p2_algos_json = Vec::new();
    let mut p2_c_total_means = Vec::new();
    let mut p2_c_walk_means = Vec::new();
    for (ai, name) in p2_names.iter().enumerate() {
        let col = &p2_cols[ai];
        let cw = summarize(&col.c_walk, 0x2000 + ai as u64);
        let ct = summarize(&col.c_total, 0x2100 + ai as u64);
        let ols = ols_log_log(&col.ns_list, &col.ops_list, 0x2200 + ai as u64);
        let mean_setup = col.setup_ops.iter().sum::<f64>() / (col.setup_ops.len() as f64);
        let peak_ram = *col.ram_bytes.iter().max().unwrap_or(&0);
        let mult_over_walk = ct.mean / cw.mean;
        p2_c_total_means.push(ct.mean);
        p2_c_walk_means.push(cw.mean);
        p2_algos_json.push(format!(
            "{{\"name\":\"{}\",\"solves\":{},\"verified\":{},\"censored\":{},\"c_walk\":{},\"c_total\":{},\"cycle_finder_multiplier\":{:.6},\"ols_total\":{},\"mean_setup_ops\":{:.2},\"peak_ram_bytes\":{},\"escapes\":{},\"wall_ms\":{:.3}}}",
            name, col.total, col.verified, col.censored, fmt_stats(&cw), fmt_stats(&ct), mult_over_walk, fmt_ols(&ols), mean_setup, peak_ram, col.escapes, col.wall_ms
        ));
    }
    let p2_total_speedup = p2_c_total_means[0] / p2_c_total_means[5];
    let p2_strict_monotone = p2_c_total_means.windows(2).all(|w| w[0] > w[1]);

    // -----------------------------------------------------------------------
    // Panel 3 & Panel 4: Cold 28 Curves (12b..18b) x 8 Seeds = 224 Solves/Algo
    // -----------------------------------------------------------------------
    let t_p34 = Instant::now();
    let p3_names = [
        "teske_r20_neg_dp",
        "teske_r64_neg_dp",
        "teske_r256_neg_dp",
        "ramanujan_opt_r16_neg_dp",
        "nonbacktrack_r20_neg_dp",
    ];
    let p4_extra_names = [
        "classic_3branch_floyd",
        "teske_r20_floyd",
        "teske_r20_brent",
    ];
    let mut p3_cols: Vec<AlgoCollector> = (0..p3_names.len()).map(|_| AlgoCollector::default()).collect();
    let mut p4_extra_cols: Vec<AlgoCollector> =
        (0..p4_extra_names.len()).map(|_| AlgoCollector::default()).collect();

    let mut ram_opt_u_lam2s = Vec::new();
    let mut ram_opt_v_lam2s = Vec::new();
    let mut ram_med_rand_lam2s = Vec::new();
    let mut ram_welch_lbs = Vec::new();
    let mut ram_eff_lam2s = Vec::new();
    let mut ramanujan_opt_wall_ms = 0.0f64;

    // A/A replay check on first 4 curves x 8 seeds = 32 runs
    let mut aa_runs = 0usize;
    let mut aa_exact = 0usize;
    let mut aa_ratio_sum = 0.0f64;

    for (ci, curve) in p3_curves.iter().enumerate() {
        let g = curve.generator();
        let n_us = curve.n as usize;
        // Cold spectral-gap optimization for ramanujan_opt_r16 on Z/NZ (zero target info!)
        let cands = if curve.n < 32_768 { 24 } else { 10 };
        let t_opt = Instant::now();
        let ram_opt = optimize_ramanujan_multipliers(
            curve.n,
            16,
            0x7777_0000 ^ (curve.n.wrapping_mul(0x9E37_79B9_7F4A_7C15)),
            cands,
        );
        ramanujan_opt_wall_ms += t_opt.elapsed().as_secs_f64() * 1000.0;
        ram_opt_u_lam2s.push(ram_opt.opt_u_lam2);
        ram_opt_v_lam2s.push(ram_opt.opt_v_lam2);
        ram_med_rand_lam2s.push(ram_opt.median_rand_lam2);
        ram_welch_lbs.push(ram_opt.welch_lb);

        // Diagnostic check of realized effective spectrum on first target of each curve
        let (cos_t, sin_t) = if curve.n <= 65_536 {
            let (ct, st) = trig_tables(n_us);
            (Some(ct), Some(st))
        } else {
            (None, None)
        };

        for (ti, tgt) in p3_targets[ci].iter().enumerate() {
            let q = curve.ec_mul(tgt.k, g);

            if ti == 0 {
                if let (Some(ct), Some(st)) = (&cos_t, &sin_t) {
                    let eff_steps: Vec<usize> = ram_opt
                        .us
                        .iter()
                        .zip(ram_opt.vs.iter())
                        .map(|(&u, &v)| mod_add(u, mod_mul(tgt.k, v, curve.n), curve.n) as usize)
                        .collect();
                    let (elam2, _) = exact_cayley_lam2(n_us, &eff_steps, ct, st);
                    ram_eff_lam2s.push(elam2);
                }
            }

            let tab20 = StepTable::random_r_adding(curve, q, 20, tgt.seed ^ 0xA020);
            let tab64 = StepTable::random_r_adding(curve, q, 64, tgt.seed ^ 0xA064);
            let tab256 = StepTable::random_r_adding(curve, q, 256, tgt.seed ^ 0xA256);
            let tab_ram = StepTable::from_multipliers(curve, q, &ram_opt.us, &ram_opt.vs);
            let tab_nb = StepTable::random_r_adding(curve, q, 20, tgt.seed ^ 0xAB20);

            // Panel 3 (5 negation-DP variants)
            let t0 = Instant::now();
            let o0 = solve_teske_dp(curve, q, &tab20, tgt.seed ^ 0x3001, true, false);
            p3_cols[0].record(curve.n, &o0, t0.elapsed().as_secs_f64() * 1000.0);

            // A/A exact replay on first 4 curves (32 runs)
            if ci < 4 {
                let o0_rep = solve_teske_dp(curve, q, &tab20, tgt.seed ^ 0x3001, true, false);
                aa_runs += 1;
                if o0_rep.k_rec == o0.k_rec
                    && o0_rep.total_ops == o0.total_ops
                    && o0_rep.walk_coll_steps == o0.walk_coll_steps
                {
                    aa_exact += 1;
                }
                aa_ratio_sum += (o0_rep.total_ops as f64) / (o0.total_ops as f64);
            }

            let t1 = Instant::now();
            let o1 = solve_teske_dp(curve, q, &tab64, tgt.seed ^ 0x3002, true, false);
            p3_cols[1].record(curve.n, &o1, t1.elapsed().as_secs_f64() * 1000.0);

            let t2 = Instant::now();
            let o2 = solve_teske_dp(curve, q, &tab256, tgt.seed ^ 0x3003, true, false);
            p3_cols[2].record(curve.n, &o2, t2.elapsed().as_secs_f64() * 1000.0);

            let t3 = Instant::now();
            let o3 = solve_teske_dp(curve, q, &tab_ram, tgt.seed ^ 0x3004, true, false);
            p3_cols[3].record(curve.n, &o3, t3.elapsed().as_secs_f64() * 1000.0);

            let t4 = Instant::now();
            let o4 = solve_teske_dp(curve, q, &tab_nb, tgt.seed ^ 0x3005, true, true);
            p3_cols[4].record(curve.n, &o4, t4.elapsed().as_secs_f64() * 1000.0);

            for (ai, o) in [&o0, &o1, &o2, &o3, &o4].iter().enumerate() {
                assert!(
                    o.verified && o.k_rec == tgt.k,
                    "Panel 3 solve failed on {} seed {} algo {}",
                    curve.id,
                    tgt.seed_idx,
                    p3_names[ai]
                );
            }

            // Panel 4 extra 3 algorithms on the exact same 28 cold curves x 8 seeds
            let te0 = Instant::now();
            let oe0 = solve_classic_3branch_floyd(curve, q, tgt.seed ^ 0x4001);
            p4_extra_cols[0].record(curve.n, &oe0, te0.elapsed().as_secs_f64() * 1000.0);

            let te1 = Instant::now();
            let oe1 = solve_teske_floyd(curve, q, &tab20, tgt.seed ^ 0x4002);
            p4_extra_cols[1].record(curve.n, &oe1, te1.elapsed().as_secs_f64() * 1000.0);

            let te2 = Instant::now();
            let oe2 = solve_teske_brent(curve, q, &tab20, tgt.seed ^ 0x4003);
            p4_extra_cols[2].record(curve.n, &oe2, te2.elapsed().as_secs_f64() * 1000.0);

            for (ai, o) in [&oe0, &oe1, &oe2].iter().enumerate() {
                assert!(
                    o.verified && o.k_rec == tgt.k,
                    "Panel 4 solve failed on {} seed {} algo {}",
                    curve.id,
                    tgt.seed_idx,
                    p4_extra_names[ai]
                );
            }
        }
    }
    let p34_wall_ms = t_p34.elapsed().as_secs_f64() * 1000.0;

    let base_c_walk = &p3_cols[0].c_walk;
    let base_c_total = &p3_cols[0].c_total;
    let floor_neg = (PI / 4.0).sqrt();
    let floor_plain = (PI / 2.0).sqrt();

    let mut p3_configs_json = Vec::new();
    let mut p3_all_in_band = true;
    let mut p3_max_abs_welch_z = 0.0f64;
    let mut p3_sub_floor_breakthroughs = 0usize;
    for (ai, name) in p3_names.iter().enumerate() {
        let col = &p3_cols[ai];
        let cw = summarize(&col.c_walk, 0x3000 + ai as u64);
        let ct = summarize(&col.c_total, 0x3100 + ai as u64);
        let ols_walk = ols_log_log(&col.ns_list, &col.walk_list, 0x3200 + ai as u64);
        let ols_tot = ols_log_log(&col.ns_list, &col.ops_list, 0x3300 + ai as u64);
        let wz_walk = if ai == 0 {
            0.0
        } else {
            welch_z(&col.c_walk, base_c_walk)
        };
        let wz_tot = if ai == 0 {
            0.0
        } else {
            welch_z(&col.c_total, base_c_total)
        };
        if cw.mean < 0.82 || cw.mean > 0.96 {
            p3_all_in_band = false;
        }
        if wz_walk.abs() > p3_max_abs_welch_z {
            p3_max_abs_welch_z = wz_walk.abs();
        }
        if cw.ci_high < floor_neg && wz_walk < -2.0 {
            p3_sub_floor_breakthroughs += 1;
        }
        let mean_setup = col.setup_ops.iter().sum::<f64>() / (col.setup_ops.len() as f64);
        let peak_ram = *col.ram_bytes.iter().max().unwrap_or(&0);
        p3_configs_json.push(format!(
            "{{\"name\":\"{}\",\"solves\":{},\"verified\":{},\"censored\":{},\"c_walk\":{},\"c_total\":{},\"welch_z_walk_vs_r20\":{:.6},\"welch_z_total_vs_r20\":{:.6},\"ols_walk\":{},\"ols_total\":{},\"mean_setup_ops\":{:.2},\"peak_ram_bytes\":{},\"escapes\":{},\"wall_ms\":{:.3}}}",
            name, col.total, col.verified, col.censored, fmt_stats(&cw), fmt_stats(&ct), wz_walk, wz_tot, fmt_ols(&ols_walk), fmt_ols(&ols_tot), mean_setup, peak_ram, col.escapes, col.wall_ms
        ));
    }

    // Panel 4: 6 key E2E algorithms across the 28 cold curves (12b..18b) = 1,344 verified solves
    let p4_spec: Vec<(&str, &AlgoCollector)> = vec![
        ("classic_3branch_floyd", &p4_extra_cols[0]),
        ("teske_r20_floyd", &p4_extra_cols[1]),
        ("teske_r20_brent", &p4_extra_cols[2]),
        ("teske_r20_neg_dp", &p3_cols[0]),
        ("teske_r256_neg_dp", &p3_cols[2]),
        ("ramanujan_opt_r16_neg_dp", &p3_cols[3]),
    ];
    let mut p4_algos_json = Vec::new();
    let mut p4_by_bits_json = Vec::new();
    let mut p4_total_solves = 0usize;
    let mut p4_total_verified = 0usize;
    let mut p4_slopes = Vec::new();

    for (ai, (name, col)) in p4_spec.iter().enumerate() {
        p4_total_solves += col.total;
        p4_total_verified += col.verified;
        let cw = summarize(&col.c_walk, 0x4000 + ai as u64);
        let ct = summarize(&col.c_total, 0x4100 + ai as u64);
        let ols_tot = ols_log_log(&col.ns_list, &col.ops_list, 0x4200 + ai as u64);
        p4_slopes.push(ols_tot.slope);
        let mean_setup = col.setup_ops.iter().sum::<f64>() / (col.setup_ops.len() as f64);
        let peak_ram = *col.ram_bytes.iter().max().unwrap_or(&0);
        p4_algos_json.push(format!(
            "{{\"name\":\"{}\",\"solves\":{},\"verified\":{},\"censored\":{},\"c_walk\":{},\"c_total\":{},\"ols_total\":{},\"mean_setup_ops\":{:.2},\"peak_ram_bytes\":{},\"wall_ms\":{:.3}}}",
            name, col.total, col.verified, col.censored, fmt_stats(&cw), fmt_stats(&ct), fmt_ols(&ols_tot), mean_setup, peak_ram, col.wall_ms
        ));
    }

    // Per-bit-length summary (12b..18b) for Panel 4 plotting
    for bits in 12u32..=18u32 {
        let mut mean_n = 0.0f64;
        let mut n_cnt = 0usize;
        let mut means_per_algo = Vec::new();
        for (_, col) in &p4_spec {
            let mut s_ops = 0.0f64;
            let mut cnt = 0usize;
            for (idx, &n_val) in col.ns_list.iter().enumerate() {
                let nb = 64 - (n_val as u64).leading_zeros();
                if nb == bits {
                    s_ops += col.ops_list[idx];
                    cnt += 1;
                    if means_per_algo.is_empty() {
                        mean_n += n_val;
                        n_cnt += 1;
                    }
                }
            }
            means_per_algo.push(s_ops / (cnt as f64));
        }
        mean_n /= n_cnt as f64;
        p4_by_bits_json.push(format!(
            "{{\"bits\":{},\"mean_n\":{:.2},\"sqrt_n\":{:.4},\"classic_3branch_floyd_ops\":{:.2},\"teske_r20_floyd_ops\":{:.2},\"teske_r20_brent_ops\":{:.2},\"teske_r20_neg_dp_ops\":{:.2},\"teske_r256_neg_dp_ops\":{:.2},\"ramanujan_opt_r16_neg_dp_ops\":{:.2}}}",
            bits, mean_n, mean_n.sqrt(),
            means_per_algo[0], means_per_algo[1], means_per_algo[2],
            means_per_algo[3], means_per_algo[4], means_per_algo[5]
        ));
    }

    let total_wall_s = t_start.elapsed().as_secs_f64();
    let mean_ram_u = ram_opt_u_lam2s.iter().sum::<f64>() / (ram_opt_u_lam2s.len() as f64);
    let mean_ram_v = ram_opt_v_lam2s.iter().sum::<f64>() / (ram_opt_v_lam2s.len() as f64);
    let mean_ram_rand = ram_med_rand_lam2s.iter().sum::<f64>() / (ram_med_rand_lam2s.len() as f64);
    let mean_ram_welch = ram_welch_lbs.iter().sum::<f64>() / (ram_welch_lbs.len() as f64);
    let mean_ram_eff = if ram_eff_lam2s.is_empty() {
        0.0
    } else {
        ram_eff_lam2s.iter().sum::<f64>() / (ram_eff_lam2s.len() as f64)
    };

    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-POLLARD-RHO-MIXING-EXPANDER-SPECTRAL-WALL-20261225\",\n\
  \"exp_id\": \"EXP-PRWM-001\",\n\
  \"wave\": \"Wave 87C\",\n\
  \"total_wall_s\": {:.6},\n\
  \"constants\": {{\n\
    \"sqrt_pi_over_2\": {:.6},\n\
    \"sqrt_pi_over_4\": {:.6}\n\
  }},\n\
  \"panel1_summary\": {{\n\
    \"total_curves\": {},\n\
    \"r_values_count\": {},\n\
    \"total_cells\": {},\n\
    \"parseval_pass_cells\": {},\n\
    \"max_parseval_err\": {:.3e},\n\
    \"welch_violations\": {},\n\
    \"min_welch_margin\": {:.6},\n\
    \"r3_mean_gap\": {:.6},\n\
    \"r20_mean_gap\": {:.6},\n\
    \"r64_mean_gap\": {:.6},\n\
    \"r3_mean_t_mix_tv\": {:.3},\n\
    \"r20_mean_t_mix_tv\": {:.3},\n\
    \"tv_collapse_r3_to_r20\": {:.3},\n\
    \"r16_max_tv_over_sqrt_n\": {:.6},\n\
    \"degraded_control_mean_gap\": {:.6},\n\
    \"wall_ms\": {:.3}\n\
  }},\n\
  \"panel1_by_r\": [\n    {}\n  ],\n\
  \"panel2_summary\": {{\n\
    \"total_curves\": {},\n\
    \"seeds_per_curve\": 12,\n\
    \"solves_per_algo\": 288,\n\
    \"total_solves\": {},\n\
    \"total_verified\": {},\n\
    \"strict_monotone_c_total\": {},\n\
    \"classic_to_teske_neg_dp_speedup\": {:.6},\n\
    \"wall_ms\": {:.3}\n\
  }},\n\
  \"panel2_algos\": [\n    {}\n  ],\n\
  \"panel3_summary\": {{\n\
    \"total_curves\": {},\n\
    \"seeds_per_curve\": 8,\n\
    \"solves_per_config\": 224,\n\
    \"total_solves\": {},\n\
    \"total_verified\": {},\n\
    \"all_c_walk_in_082_096\": {},\n\
    \"max_abs_welch_z_walk\": {:.6},\n\
    \"sub_floor_breakthroughs\": {},\n\
    \"ramanujan_diag\": {{\n\
      \"mean_welch_lb_r16\": {:.6},\n\
      \"mean_median_rand_lam2\": {:.6},\n\
      \"mean_opt_u_lam2\": {:.6},\n\
      \"mean_opt_v_lam2\": {:.6},\n\
      \"mean_realized_eff_lam2_12_16b\": {:.6},\n\
      \"opt_wall_ms\": {:.3}\n\
    }}\n\
  }},\n\
  \"panel3_configs\": [\n    {}\n  ],\n\
  \"panel4_summary\": {{\n\
    \"total_curves\": {},\n\
    \"seeds_per_curve\": 8,\n\
    \"solves_per_algo\": 224,\n\
    \"total_solves\": {},\n\
    \"total_verified\": {},\n\
    \"min_ols_slope\": {:.6},\n\
    \"max_ols_slope\": {:.6},\n\
    \"aa_control_runs\": {},\n\
    \"aa_control_exact\": {},\n\
    \"aa_control_mean_ratio\": {:.8},\n\
    \"wall_ms\": {:.3}\n\
  }},\n\
  \"panel4_algos\": [\n    {}\n  ],\n\
  \"panel4_by_bits\": [\n    {}\n  ]\n\
}}\n",
        total_wall_s,
        floor_plain,
        floor_neg,
        p1_curves.len(),
        r_values.len(),
        p1_cells.len(),
        p1_parseval_pass,
        p1_max_parseval_err,
        p1_welch_violations,
        p1_min_welch_margin,
        r3_mean_gap,
        r20_mean_gap,
        r64_mean_gap,
        r3_mean_tv,
        r20_mean_tv,
        tv_collapse_r3_to_r20,
        r16_max_tv_ratio,
        deg_mean_gap,
        p1_wall_ms,
        p1_by_r_json.join(",\n    "),
        p2_curves.len(),
        p2_cols.iter().map(|c| c.total).sum::<usize>(),
        p2_cols.iter().map(|c| c.verified).sum::<usize>(),
        p2_strict_monotone,
        p2_total_speedup,
        p2_wall_ms,
        p2_algos_json.join(",\n    "),
        p3_curves.len(),
        p3_cols.iter().map(|c| c.total).sum::<usize>(),
        p3_cols.iter().map(|c| c.verified).sum::<usize>(),
        p3_all_in_band,
        p3_max_abs_welch_z,
        p3_sub_floor_breakthroughs,
        mean_ram_welch,
        mean_ram_rand,
        mean_ram_u,
        mean_ram_v,
        mean_ram_eff,
        ramanujan_opt_wall_ms,
        p3_configs_json.join(",\n    "),
        p3_curves.len(),
        p4_total_solves,
        p4_total_verified,
        p4_slopes.iter().copied().fold(f64::INFINITY, f64::min),
        p4_slopes.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        aa_runs,
        aa_exact,
        aa_ratio_sum / (aa_runs as f64),
        p34_wall_ms,
        p4_algos_json.join(",\n    "),
        p4_by_bits_json.join(",\n    "),
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed creating output dir");
    }
    fs::write(&out_path, json).expect("failed writing results.json");
    eprintln!(
        "Wave 87C sweep complete in {:.3}s | P1={}/{} Parseval, TV collapse={:.1}x | P2={}/{} verified, speedup={:.2}x | P3={}/{} verified, max|Z|={:.3} | P4={}/{} verified, AA={}/{}",
        total_wall_s,
        p1_parseval_pass,
        p1_cells.len(),
        tv_collapse_r3_to_r20,
        p2_cols.iter().map(|c| c.verified).sum::<usize>(),
        p2_cols.iter().map(|c| c.total).sum::<usize>(),
        p2_total_speedup,
        p3_cols.iter().map(|c| c.verified).sum::<usize>(),
        p3_cols.iter().map(|c| c.total).sum::<usize>(),
        p3_max_abs_welch_z,
        p4_total_verified,
        p4_total_solves,
        aa_exact,
        aa_runs,
    );
}
