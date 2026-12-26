#![forbid(unsafe_code)]

use prime_1lp_2lp_percolation::{
    generate_prime_order_curves, ols_fit, run_ec_1lp_sweep, run_ec_2lp_percolation_sweep,
    run_panel1a_er_percolation, run_panel1b_fpstar_controls, solve_ec_0lp_s3_ic,
    solve_ec_1lp_degenerate_b1, solve_ec_1lp_optimal_bl_ic, solve_ec_2lp_percolation_ic,
    solve_ec_pollard_rho_neg_w16, EcE2eCurveRow, OlsFit, SplitMix64,
};
use std::collections::HashMap;
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Minimal Zero-Dependency JSON Parser for SEEDS.json
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
enum JsonVal {
    Num(f64),
    Str(String),
    Bool,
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
    fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Num(x) => *x as u64,
            _ => panic!("expected JSON number"),
        }
    }
    fn as_f64(&self) -> f64 {
        match self {
            JsonVal::Num(x) => *x,
            _ => panic!("expected JSON number"),
        }
    }
    fn as_str(&self) -> &str {
        match self {
            JsonVal::Str(s) => s,
            _ => panic!("expected JSON string"),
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
    fn parse_val(&mut self) -> JsonVal {
        self.skip_ws();
        match self.bytes[self.pos] {
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b'"' => JsonVal::Str(self.parse_str()),
            b't' => {
                self.pos += 4;
                JsonVal::Bool
            }
            b'f' => {
                self.pos += 5;
                JsonVal::Bool
            }
            _ => self.parse_num(),
        }
    }
    fn parse_str(&mut self) -> String {
        assert_eq!(self.bytes[self.pos], b'"');
        self.pos += 1;
        let mut out = String::new();
        while self.pos < self.bytes.len() && self.bytes[self.pos] != b'"' {
            if self.bytes[self.pos] == b'\\' {
                self.pos += 1;
            }
            out.push(self.bytes[self.pos] as char);
            self.pos += 1;
        }
        self.pos += 1;
        out
    }
    fn parse_num(&mut self) -> JsonVal {
        let start = self.pos;
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            if b.is_ascii_digit() || b == b'-' || b == b'+' || b == b'.' || b == b'e' || b == b'E' {
                self.pos += 1;
            } else {
                break;
            }
        }
        let s = std::str::from_utf8(&self.bytes[start..self.pos]).unwrap();
        JsonVal::Num(s.parse::<f64>().unwrap())
    }
    fn parse_arr(&mut self) -> JsonVal {
        self.pos += 1; // '['
        let mut items = Vec::new();
        loop {
            self.skip_ws();
            if self.bytes[self.pos] == b']' {
                self.pos += 1;
                break;
            }
            items.push(self.parse_val());
            self.skip_ws();
            if self.bytes[self.pos] == b',' {
                self.pos += 1;
            }
        }
        JsonVal::Arr(items)
    }
    fn parse_obj(&mut self) -> JsonVal {
        self.pos += 1; // '{'
        let mut map = HashMap::new();
        loop {
            self.skip_ws();
            if self.bytes[self.pos] == b'}' {
                self.pos += 1;
                break;
            }
            let key = self.parse_str();
            self.skip_ws();
            assert_eq!(self.bytes[self.pos], b':');
            self.pos += 1;
            let val = self.parse_val();
            map.insert(key, val);
            self.skip_ws();
            if self.bytes[self.pos] == b',' {
                self.pos += 1;
            }
        }
        JsonVal::Obj(map)
    }
}

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6}}}",
        f.n, f.slope, f.intercept, f.r2, f.ci95_low, f.ci95_high
    )
}

fn mean_f64(xs: &[f64]) -> f64 {
    xs.iter().sum::<f64>() / xs.len() as f64
}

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
            other => panic!("unknown flag: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let wall_t0 = Instant::now();
    let raw_seeds = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let root = JsonParser::new(&raw_seeds).parse_val();
    let obj = root.as_obj();
    let study_id = obj["study_id"].as_str().to_string();
    let streams = obj["streams"].as_obj();

    // ---- Panel 1A: Erdos-Renyi G(V, E) Percolation ----
    let er_cfg = obj["control_er"].as_obj();
    let er_vs: Vec<usize> = er_cfg["vertex_counts"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as usize)
        .collect();
    let er_ratios: Vec<f64> = er_cfg["edge_ratios"]
        .as_arr()
        .iter()
        .map(JsonVal::as_f64)
        .collect();
    let er_trials = er_cfg["trials_per_cell"].as_u64() as usize;
    let p1a_rows = run_panel1a_er_percolation(
        &er_vs,
        &er_ratios,
        er_trials,
        streams["control_er_graphs"].as_u64(),
    );
    let p1a_total_graphs: usize = p1a_rows.iter().map(|r| r.trials).sum();
    let p1a_euler_verified: usize = p1a_rows.iter().map(|r| r.euler_verified).sum();
    let p1a_core_verified: usize = p1a_rows.iter().map(|r| r.two_core_invariant_verified).sum();
    assert_eq!(p1a_euler_verified, p1a_total_graphs);
    assert_eq!(p1a_core_verified, p1a_total_graphs);

    let v2048_r025 = p1a_rows
        .iter()
        .find(|r| r.v == 2048 && (r.edge_ratio - 0.25).abs() < 1e-9)
        .unwrap();
    let v2048_r050 = p1a_rows
        .iter()
        .find(|r| r.v == 2048 && (r.edge_ratio - 0.50).abs() < 1e-9)
        .unwrap();
    let v2048_r125 = p1a_rows
        .iter()
        .find(|r| r.v == 2048 && (r.edge_ratio - 1.25).abs() < 1e-9)
        .unwrap();

    // ---- Panel 1B: Live F_p^* 0LP vs 1LP vs 2LP Index Calculus + F_p^* Pollard Rho ----
    let fp_cfg = obj["control_fpstar"].as_obj();
    let fp_bits: Vec<u32> = fp_cfg["prime_bits"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let mut fb_map = HashMap::new();
    for (k, v) in fp_cfg["fb_bound_by_bits"].as_obj() {
        fb_map.insert(k.parse::<u32>().unwrap(), v.as_u64());
    }
    let fp_slack = fp_cfg["extra_relations_slack"].as_u64() as usize;
    let p1b_rows = run_panel1b_fpstar_controls(
        &fp_bits,
        &fb_map,
        fp_slack,
        streams["control_fpstar_primes"].as_u64(),
        streams["control_fpstar_targets"].as_u64(),
        streams["control_fpstar_harvest"].as_u64(),
        streams["control_fpstar_rho"].as_u64(),
    );
    let p1b_ic_verified: usize = p1b_rows
        .iter()
        .map(|r| usize::from(r.lp0.verified) + usize::from(r.lp1.verified) + usize::from(r.lp2.verified))
        .sum();
    let p1b_rho_verified: usize = p1b_rows.iter().filter(|r| r.rho_verified).count();
    assert_eq!(p1b_ic_verified, p1b_rows.len() * 3);
    assert_eq!(p1b_rho_verified, p1b_rows.len());

    let fp_log2_ell: Vec<f64> = p1b_rows.iter().map(|r| (r.ell as f64).log2()).collect();
    let fp_ols_0lp_trials = ols_fit(
        &fp_log2_ell,
        &p1b_rows.iter().map(|r| (r.lp0.trials as f64).log2()).collect::<Vec<_>>(),
    );
    let fp_ols_1lp_trials = ols_fit(
        &fp_log2_ell,
        &p1b_rows.iter().map(|r| (r.lp1.trials as f64).log2()).collect::<Vec<_>>(),
    );
    let fp_ols_2lp_trials = ols_fit(
        &fp_log2_ell,
        &p1b_rows.iter().map(|r| (r.lp2.trials as f64).log2()).collect::<Vec<_>>(),
    );
    let fp_ols_2lp_total_ops = ols_fit(
        &fp_log2_ell,
        &p1b_rows.iter().map(|r| (r.lp2.total_ops as f64).log2()).collect::<Vec<_>>(),
    );
    let fp_ols_rho_steps = ols_fit(
        &fp_log2_ell,
        &p1b_rows.iter().map(|r| (r.rho_steps as f64).log2()).collect::<Vec<_>>(),
    );
    let high_fp: Vec<_> = p1b_rows.iter().filter(|r| r.bits >= 24).collect();
    let mean_1lp_speedup_24_28 = mean_f64(
        &high_fp
            .iter()
            .map(|r| r.lp0.trials as f64 / r.lp1.trials as f64)
            .collect::<Vec<_>>(),
    );
    let mean_2lp_speedup_24_28 = mean_f64(
        &high_fp
            .iter()
            .map(|r| r.lp0.trials as f64 / r.lp2.trials as f64)
            .collect::<Vec<_>>(),
    );
    let max_2lp_speedup_28 = p1b_rows
        .iter()
        .filter(|r| r.bits == 28)
        .map(|r| r.lp0.trials as f64 / r.lp2.trials as f64)
        .fold(0.0_f64, f64::max);
    let mean_28_rho_over_2lp_trials = mean_f64(
        &p1b_rows
            .iter()
            .filter(|r| r.bits == 28)
            .map(|r| r.rho_steps as f64 / r.lp2.trials as f64)
            .collect::<Vec<_>>(),
    );

    // ---- Panel 2: 32 Prime-Order E(F_p) Curves (12b..18b) ----
    let ec_cfg = obj["ec_panel"].as_obj();
    let ec_bits: Vec<u32> = ec_cfg["curve_bits"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let rho_targets_per_curve = ec_cfg["rho_targets_per_curve"].as_u64() as usize;
    let ec_slack = ec_cfg["extra_relations_slack"].as_u64() as usize;
    let lp2_mults: Vec<f64> = ec_cfg["lp2_v_multipliers_of_sqrt_n"]
        .as_arr()
        .iter()
        .map(JsonVal::as_f64)
        .collect();

    let curves = generate_prime_order_curves(&ec_bits, streams["ec_curve_gen"].as_u64());
    let mut rng_q = SplitMix64::new(streams["ec_target_q"].as_u64());
    let mut rng_rho = SplitMix64::new(streams["ec_rho_walks"].as_u64());
    let mut rng_1lp = SplitMix64::new(streams["ec_1lp_sweep"].as_u64());
    let mut rng_2lp = SplitMix64::new(streams["ec_2lp_percolation"].as_u64());
    let mut rng_e2e = SplitMix64::new(streams["ec_e2e_solvers"].as_u64());

    let mut test1_rows = Vec::new();
    let mut test2_rows = Vec::new();
    let mut e2e_rows = Vec::new();

    for (cidx, &(bits, curve)) in curves.iter().enumerate() {
        let k_main = 2 + rng_q.next_range(curve.n - 3);
        let q_main = curve.mul(curve.g, k_main);

        // Test 1: 1LP |B_L| sweep
        let s1 = run_ec_1lp_sweep(cidx, bits, &curve, q_main, ec_slack, &mut rng_1lp);
        for row in &s1 {
            assert_eq!(row.relations_verified, row.merged_relations);
        }
        test1_rows.extend(s1);

        // Test 2: 2LP percolation |B_L| cancellation sweep
        let s2 = run_ec_2lp_percolation_sweep(cidx, bits, &curve, q_main, &lp2_mults, &mut rng_2lp);
        for row in &s2 {
            assert_eq!(row.edges_verified, row.total_edges);
        }
        test2_rows.extend(s2);

        // Test 3: End-to-End 5-arm ECDLP solves
        let mut rho_ops_sum = 0.0;
        let mut rho_wall_sum = 0.0;
        let mut rho_peak = 0usize;
        let mut rho_ok = 0usize;
        for t_idx in 0..rho_targets_per_curve {
            let qt = if t_idx == 0 {
                q_main
            } else {
                let kt = 2 + rng_q.next_range(curve.n - 3);
                curve.mul(curve.g, kt)
            };
            let st = solve_ec_pollard_rho_neg_w16(&curve, qt, &mut rng_rho);
            assert!(st.verified, "rho failed on curve {cidx}");
            rho_ops_sum += st.ops as f64;
            rho_wall_sum += st.wall_ms;
            rho_peak = rho_peak.max(st.peak_bytes);
            if st.verified {
                rho_ok += 1;
            }
        }
        let ec_0lp_s3 = solve_ec_0lp_s3_ic(&curve, q_main, ec_slack, &mut rng_e2e);
        let ec_1lp_opt = solve_ec_1lp_optimal_bl_ic(&curve, q_main, ec_slack, &mut rng_e2e);
        let ec_1lp_b1 = solve_ec_1lp_degenerate_b1(&curve, q_main, &mut rng_e2e);
        let ec_2lp_perc = solve_ec_2lp_percolation_ic(&curve, q_main, &mut rng_e2e);
        assert!(ec_0lp_s3.verified, "0lp_s3 failed on curve {cidx}");
        assert!(ec_1lp_opt.verified, "1lp_opt failed on curve {cidx}");
        assert!(ec_1lp_b1.verified, "1lp_b1 failed on curve {cidx}");
        assert!(ec_2lp_perc.verified, "2lp_perc failed on curve {cidx}");

        e2e_rows.push(EcE2eCurveRow {
            curve_idx: cidx,
            bits,
            p: curve.p,
            n: curve.n,
            rho_mean_ops: rho_ops_sum / rho_targets_per_curve as f64,
            rho_peak_bytes: rho_peak,
            rho_mean_wall_ms: rho_wall_sum / rho_targets_per_curve as f64,
            rho_verified_count: rho_ok,
            rho_total_count: rho_targets_per_curve,
            ec_0lp_s3,
            ec_1lp_opt,
            ec_1lp_b1,
            ec_2lp_perc,
        });
    }

    // ---- Aggregate Summaries & OLS Fits ----
    let t1_labels = ["1xB", "2xB", "4xB", "sqrtN", "halfN", "fullN"];
    let mut t1_tier_summary = Vec::new();
    for &lbl in &t1_labels {
        let sub: Vec<_> = test1_rows.iter().filter(|r| r.bl_label == lbl).collect();
        let mean_ratio_theory = mean_f64(&sub.iter().map(|r| r.ratio_to_theory).collect::<Vec<_>>());
        let mean_ppr_18 = mean_f64(
            &sub.iter()
                .filter(|r| r.bits == 18)
                .map(|r| r.probes_per_relation)
                .collect::<Vec<_>>(),
        );
        let mean_total_18 = mean_f64(
            &sub.iter()
                .filter(|r| r.bits == 18)
                .map(|r| r.total_ops as f64)
                .collect::<Vec<_>>(),
        );
        let xs: Vec<f64> = sub.iter().map(|r| (r.n as f64).log2()).collect();
        let ys: Vec<f64> = sub.iter().map(|r| (r.harvest_probes as f64).log2()).collect();
        let fit = ols_fit(&xs, &ys);
        t1_tier_summary.push((lbl, mean_ratio_theory, mean_ppr_18, mean_total_18, fit));
    }
    let t1_total_rels: usize = test1_rows.iter().map(|r| r.merged_relations).sum();
    let t1_verified_rels: usize = test1_rows.iter().map(|r| r.relations_verified).sum();
    let t1_fulln_slower_than_rho = e2e_rows
        .iter()
        .filter(|r| (r.ec_1lp_opt.ops as f64) > r.rho_mean_ops)
        .count();

    let mut t2_tier_summary = Vec::new();
    for &m in &lp2_mults {
        let sub: Vec<_> = test2_rows
            .iter()
            .filter(|r| (r.v_mult - m).abs() < 1e-9)
            .collect();
        let mean_pn = mean_f64(&sub.iter().map(|r| r.probes_over_n_at_half_v).collect::<Vec<_>>());
        let mean_lcc_half = mean_f64(&sub.iter().map(|r| r.lcc_frac_at_half_v).collect::<Vec<_>>());
        let mean_lcc_3q = mean_f64(&sub.iter().map(|r| r.lcc_frac_at_3q_v).collect::<Vec<_>>());
        let mean_b1_half = mean_f64(&sub.iter().map(|r| r.beta1_at_half_v as f64).collect::<Vec<_>>());
        let mean_b1_3q = mean_f64(&sub.iter().map(|r| r.beta1_at_3q_v as f64).collect::<Vec<_>>());
        let xs: Vec<f64> = sub.iter().map(|r| (r.n as f64).log2()).collect();
        let ys: Vec<f64> = sub.iter().map(|r| (r.probes_at_half_v as f64).log2()).collect();
        let fit = ols_fit(&xs, &ys);
        t2_tier_summary.push((m, mean_pn, mean_lcc_half, mean_lcc_3q, mean_b1_half, mean_b1_3q, fit));
    }
    let t2_total_edges: usize = test2_rows.iter().map(|r| r.total_edges).sum();
    let t2_verified_edges: usize = test2_rows.iter().map(|r| r.edges_verified).sum();
    let t2_min_tier_pn = t2_tier_summary.iter().map(|t| t.1).fold(f64::INFINITY, f64::min);
    let t2_max_tier_pn = t2_tier_summary.iter().map(|t| t.1).fold(0.0_f64, f64::max);
    let t2_cancellation_spread_ratio = t2_max_tier_pn / t2_min_tier_pn;

    let ec_log2_n: Vec<f64> = e2e_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let ols_ec_rho = ols_fit(
        &ec_log2_n,
        &e2e_rows.iter().map(|r| r.rho_mean_ops.log2()).collect::<Vec<_>>(),
    );
    let ols_ec_0lp = ols_fit(
        &ec_log2_n,
        &e2e_rows.iter().map(|r| (r.ec_0lp_s3.ops as f64).log2()).collect::<Vec<_>>(),
    );
    let ols_ec_1lp_opt = ols_fit(
        &ec_log2_n,
        &e2e_rows.iter().map(|r| (r.ec_1lp_opt.ops as f64).log2()).collect::<Vec<_>>(),
    );
    let ols_ec_1lp_b1 = ols_fit(
        &ec_log2_n,
        &e2e_rows.iter().map(|r| (r.ec_1lp_b1.ops as f64).log2()).collect::<Vec<_>>(),
    );
    let ols_ec_2lp_perc = ols_fit(
        &ec_log2_n,
        &e2e_rows.iter().map(|r| (r.ec_2lp_perc.ops as f64).log2()).collect::<Vec<_>>(),
    );

    let rows_18: Vec<_> = e2e_rows.iter().filter(|r| r.bits == 18).collect();
    let mean_18_rho_ops = mean_f64(&rows_18.iter().map(|r| r.rho_mean_ops).collect::<Vec<_>>());
    let mean_18_0lp_ops = mean_f64(&rows_18.iter().map(|r| r.ec_0lp_s3.ops as f64).collect::<Vec<_>>());
    let mean_18_1lp_opt_ops = mean_f64(&rows_18.iter().map(|r| r.ec_1lp_opt.ops as f64).collect::<Vec<_>>());
    let mean_18_1lp_b1_ops = mean_f64(&rows_18.iter().map(|r| r.ec_1lp_b1.ops as f64).collect::<Vec<_>>());
    let mean_18_2lp_ops = mean_f64(&rows_18.iter().map(|r| r.ec_2lp_perc.ops as f64).collect::<Vec<_>>());
    let mean_18_rho_ram = mean_f64(&rows_18.iter().map(|r| r.rho_peak_bytes as f64).collect::<Vec<_>>());
    let mean_18_1lp_b1_ram = mean_f64(&rows_18.iter().map(|r| r.ec_1lp_b1.peak_bytes as f64).collect::<Vec<_>>());
    let max_rho_ram: usize = e2e_rows.iter().map(|r| r.rho_peak_bytes).max().unwrap_or(0);
    let total_s3_verified: u64 = e2e_rows.iter().map(|r| r.ec_0lp_s3.extra_count).sum();
    let total_rho_solves: usize = e2e_rows.iter().map(|r| r.rho_total_count).sum();
    let total_rho_verified: usize = e2e_rows.iter().map(|r| r.rho_verified_count).sum();
    let total_wall_s = wall_t0.elapsed().as_secs_f64();

    // ---- Serialize JSON ----
    let mut j = String::with_capacity(1 << 18);
    writeln!(j, "{{").unwrap();
    writeln!(j, "  \"study_id\": \"{}\",", study_id).unwrap();
    writeln!(j, "  \"wall_s\": {:.6},", total_wall_s).unwrap();

    // panel1a_summary
    writeln!(j, "  \"panel1a_summary\": {{").unwrap();
    writeln!(j, "    \"total_graphs\": {},", p1a_total_graphs).unwrap();
    writeln!(j, "    \"euler_verified\": {},", p1a_euler_verified).unwrap();
    writeln!(j, "    \"two_core_invariant_verified\": {},", p1a_core_verified).unwrap();
    writeln!(j, "    \"v2048_r025_lcc_frac\": {:.6},", v2048_r025.mean_lcc_frac).unwrap();
    writeln!(j, "    \"v2048_r050_lcc_frac\": {:.6},", v2048_r050.mean_lcc_frac).unwrap();
    writeln!(j, "    \"v2048_r125_lcc_frac\": {:.6},", v2048_r125.mean_lcc_frac).unwrap();
    writeln!(j, "    \"v2048_r025_beta1_over_v\": {:.6},", v2048_r025.mean_beta1_over_v).unwrap();
    writeln!(j, "    \"v2048_r050_beta1_over_v\": {:.6},", v2048_r050.mean_beta1_over_v).unwrap();
    writeln!(j, "    \"v2048_r125_beta1_over_v\": {:.6}", v2048_r125.mean_beta1_over_v).unwrap();
    writeln!(j, "  }},").unwrap();

    // panel1a_rows
    writeln!(j, "  \"panel1a_rows\": [").unwrap();
    for (idx, r) in p1a_rows.iter().enumerate() {
        let comma = if idx + 1 < p1a_rows.len() { "," } else { "" };
        writeln!(
            j,
            "    {{\"v\":{},\"edge_ratio\":{:.2},\"edges\":{},\"trials\":{},\"mean_lcc_frac\":{:.6},\"mean_beta1\":{:.4},\"mean_beta1_over_v\":{:.6},\"mean_core_v_frac\":{:.6},\"euler_verified\":{},\"two_core_invariant_verified\":{}}}{}",
            r.v, r.edge_ratio, r.edges, r.trials, r.mean_lcc_frac, r.mean_beta1,
            r.mean_beta1_over_v, r.mean_core_v_frac, r.euler_verified, r.two_core_invariant_verified, comma
        ).unwrap();
    }
    writeln!(j, "  ],").unwrap();

    // panel1b_summary
    writeln!(j, "  \"panel1b_summary\": {{").unwrap();
    writeln!(j, "    \"total_primes\": {},", p1b_rows.len()).unwrap();
    writeln!(j, "    \"ic_solves_verified\": {},", p1b_ic_verified).unwrap();
    writeln!(j, "    \"ic_solves_total\": {},", p1b_rows.len() * 3).unwrap();
    writeln!(j, "    \"rho_solves_verified\": {},", p1b_rho_verified).unwrap();
    writeln!(j, "    \"mean_1lp_trial_speedup_24_28b\": {:.6},", mean_1lp_speedup_24_28).unwrap();
    writeln!(j, "    \"mean_2lp_trial_speedup_24_28b\": {:.6},", mean_2lp_speedup_24_28).unwrap();
    writeln!(j, "    \"max_2lp_trial_speedup_28b\": {:.6},", max_2lp_speedup_28).unwrap();
    writeln!(j, "    \"mean_28b_rho_over_2lp_trials\": {:.6},", mean_28_rho_over_2lp_trials).unwrap();
    writeln!(j, "    \"ols_0lp_trials\": {},", fmt_ols(&fp_ols_0lp_trials)).unwrap();
    writeln!(j, "    \"ols_1lp_trials\": {},", fmt_ols(&fp_ols_1lp_trials)).unwrap();
    writeln!(j, "    \"ols_2lp_trials\": {},", fmt_ols(&fp_ols_2lp_trials)).unwrap();
    writeln!(j, "    \"ols_2lp_total_ops\": {},", fmt_ols(&fp_ols_2lp_total_ops)).unwrap();
    writeln!(j, "    \"ols_rho_steps\": {}", fmt_ols(&fp_ols_rho_steps)).unwrap();
    writeln!(j, "  }},").unwrap();

    // panel1b_rows
    writeln!(j, "  \"panel1b_rows\": [").unwrap();
    for (idx, r) in p1b_rows.iter().enumerate() {
        let comma = if idx + 1 < p1b_rows.len() { "," } else { "" };
        writeln!(
            j,
            "    {{\"bits\":{},\"p\":{},\"ell\":{},\"fb_bound\":{},\"fb_size\":{},\"lp0_trials\":{},\"lp0_total_ops\":{},\"lp0_wall_ms\":{:.4},\"lp1_trials\":{},\"lp1_partials\":{},\"lp1_total_ops\":{},\"lp1_wall_ms\":{:.4},\"lp2_trials\":{},\"lp2_p1\":{},\"lp2_p2\":{},\"lp2_core_v\":{},\"lp2_core_e\":{},\"lp2_core_beta1\":{},\"lp2_total_ops\":{},\"lp2_wall_ms\":{:.4},\"rho_steps\":{},\"rho_wall_ms\":{:.4},\"speedup_1lp_vs_0lp\":{:.4},\"speedup_2lp_vs_0lp\":{:.4}}}{}",
            r.bits, r.p, r.ell, r.fb_bound, r.fb_size,
            r.lp0.trials, r.lp0.total_ops, r.lp0.wall_ms,
            r.lp1.trials, r.lp1.partials_1lp, r.lp1.total_ops, r.lp1.wall_ms,
            r.lp2.trials, r.lp2.partials_1lp, r.lp2.partials_2lp,
            r.lp2.core_vertices, r.lp2.core_edges, r.lp2.core_beta1,
            r.lp2.total_ops, r.lp2.wall_ms,
            r.rho_steps, r.rho_wall_ms,
            r.lp0.trials as f64 / r.lp1.trials as f64,
            r.lp0.trials as f64 / r.lp2.trials as f64,
            comma
        ).unwrap();
    }
    writeln!(j, "  ],").unwrap();

    // panel2_summary
    writeln!(j, "  \"panel2_summary\": {{").unwrap();
    writeln!(j, "    \"total_curves\": {},", curves.len()).unwrap();
    writeln!(j, "    \"test1_total_cells\": {},", test1_rows.len()).unwrap();
    writeln!(j, "    \"test1_total_merged_relations\": {},", t1_total_rels).unwrap();
    writeln!(j, "    \"test1_verified_merged_relations\": {},", t1_verified_rels).unwrap();
    writeln!(j, "    \"test1_1lp_opt_slower_than_rho_curves\": {},", t1_fulln_slower_than_rho).unwrap();
    writeln!(j, "    \"test1_tier_summary\": [").unwrap();
    for (idx, (lbl, mrat, mppr, mtot, fit)) in t1_tier_summary.iter().enumerate() {
        let comma = if idx + 1 < t1_tier_summary.len() { "," } else { "" };
        writeln!(
            j,
            "      {{\"bl_label\":\"{}\",\"mean_ratio_to_theory\":{:.6},\"mean_18b_probes_per_rel\":{:.4},\"mean_18b_total_ops\":{:.2},\"ols_harvest_probes\":{}}}{}",
            lbl, mrat, mppr, mtot, fmt_ols(fit), comma
        ).unwrap();
    }
    writeln!(j, "    ],").unwrap();
    writeln!(j, "    \"test2_total_cells\": {},", test2_rows.len()).unwrap();
    writeln!(j, "    \"test2_total_edges\": {},", t2_total_edges).unwrap();
    writeln!(j, "    \"test2_verified_edges\": {},", t2_verified_edges).unwrap();
    writeln!(j, "    \"test2_min_tier_probes_over_n\": {:.6},", t2_min_tier_pn).unwrap();
    writeln!(j, "    \"test2_max_tier_probes_over_n\": {:.6},", t2_max_tier_pn).unwrap();
    writeln!(j, "    \"test2_cancellation_spread_ratio\": {:.6},", t2_cancellation_spread_ratio).unwrap();
    writeln!(j, "    \"test2_tier_summary\": [").unwrap();
    for (idx, (m, mpn, mlh, ml3, mbh, mb3, fit)) in t2_tier_summary.iter().enumerate() {
        let comma = if idx + 1 < t2_tier_summary.len() { "," } else { "" };
        writeln!(
            j,
            "      {{\"v_mult_sqrt_n\":{:.2},\"mean_probes_over_n_at_half_v\":{:.6},\"mean_lcc_frac_at_half_v\":{:.6},\"mean_lcc_frac_at_3q_v\":{:.6},\"mean_beta1_at_half_v\":{:.4},\"mean_beta1_at_3q_v\":{:.4},\"ols_probes_at_half_v\":{}}}{}",
            m, mpn, mlh, ml3, mbh, mb3, fmt_ols(fit), comma
        ).unwrap();
    }
    writeln!(j, "    ],").unwrap();
    writeln!(j, "    \"e2e_rho_total\": {},", total_rho_solves).unwrap();
    writeln!(j, "    \"e2e_rho_verified\": {},", total_rho_verified).unwrap();
    writeln!(j, "    \"e2e_0lp_s3_verified\": {},", e2e_rows.iter().filter(|r| r.ec_0lp_s3.verified).count()).unwrap();
    writeln!(j, "    \"e2e_1lp_opt_verified\": {},", e2e_rows.iter().filter(|r| r.ec_1lp_opt.verified).count()).unwrap();
    writeln!(j, "    \"e2e_1lp_b1_verified\": {},", e2e_rows.iter().filter(|r| r.ec_1lp_b1.verified).count()).unwrap();
    writeln!(j, "    \"e2e_2lp_perc_verified\": {},", e2e_rows.iter().filter(|r| r.ec_2lp_perc.verified).count()).unwrap();
    writeln!(j, "    \"total_s3_relations_verified\": {},", total_s3_verified).unwrap();
    writeln!(j, "    \"max_rho_peak_bytes\": {},", max_rho_ram).unwrap();
    writeln!(j, "    \"mean_18b_ops\": {{").unwrap();
    writeln!(j, "      \"pollard_rho_neg_w16\": {:.2},", mean_18_rho_ops).unwrap();
    writeln!(j, "      \"ec_1lp_degenerate_b1\": {:.2},", mean_18_1lp_b1_ops).unwrap();
    writeln!(j, "      \"ec_1lp_optimal_bl_ic\": {:.2},", mean_18_1lp_opt_ops).unwrap();
    writeln!(j, "      \"ec_0lp_s3_ic\": {:.2},", mean_18_0lp_ops).unwrap();
    writeln!(j, "      \"ec_2lp_percolation_ic\": {:.2}", mean_18_2lp_ops).unwrap();
    writeln!(j, "    }},").unwrap();
    writeln!(j, "    \"mean_18b_ram_bytes\": {{").unwrap();
    writeln!(j, "      \"pollard_rho_neg_w16\": {:.2},", mean_18_rho_ram).unwrap();
    writeln!(j, "      \"ec_1lp_degenerate_b1\": {:.2}", mean_18_1lp_b1_ram).unwrap();
    writeln!(j, "    }},").unwrap();
    writeln!(j, "    \"ols_e2e_ops\": {{").unwrap();
    writeln!(j, "      \"pollard_rho_neg_w16\": {},", fmt_ols(&ols_ec_rho)).unwrap();
    writeln!(j, "      \"ec_1lp_degenerate_b1\": {},", fmt_ols(&ols_ec_1lp_b1)).unwrap();
    writeln!(j, "      \"ec_1lp_optimal_bl_ic\": {},", fmt_ols(&ols_ec_1lp_opt)).unwrap();
    writeln!(j, "      \"ec_0lp_s3_ic\": {},", fmt_ols(&ols_ec_0lp)).unwrap();
    writeln!(j, "      \"ec_2lp_percolation_ic\": {}", fmt_ols(&ols_ec_2lp_perc)).unwrap();
    writeln!(j, "    }}").unwrap();
    writeln!(j, "  }},").unwrap();

    // Compact per-curve e2e rows
    writeln!(j, "  \"panel2_e2e_rows\": [").unwrap();
    for (idx, r) in e2e_rows.iter().enumerate() {
        let comma = if idx + 1 < e2e_rows.len() { "," } else { "" };
        writeln!(
            j,
            "    {{\"curve_idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"rho_ops\":{:.2},\"rho_ram\":{},\"lp0_s3_ops\":{},\"lp0_s3_ram\":{},\"lp1_opt_ops\":{},\"lp1_opt_ram\":{},\"lp1_b1_ops\":{},\"lp1_b1_ram\":{},\"lp2_perc_ops\":{},\"lp2_perc_edges\":{}}}{}",
            r.curve_idx, r.bits, r.p, r.n, r.rho_mean_ops, r.rho_peak_bytes,
            r.ec_0lp_s3.ops, r.ec_0lp_s3.peak_bytes,
            r.ec_1lp_opt.ops, r.ec_1lp_opt.peak_bytes,
            r.ec_1lp_b1.ops, r.ec_1lp_b1.peak_bytes,
            r.ec_2lp_perc.ops, r.ec_2lp_perc.extra_count,
            comma
        ).unwrap();
    }
    writeln!(j, "  ],").unwrap();

    // Test 1 compact sweep rows
    writeln!(j, "  \"panel2_test1_rows\": [").unwrap();
    for (idx, r) in test1_rows.iter().enumerate() {
        let comma = if idx + 1 < test1_rows.len() { "," } else { "" };
        writeln!(
            j,
            "    {{\"c\":{},\"b\":{},\"n\":{},\"fb\":{},\"lbl\":\"{}\",\"bl\":{},\"probes\":{},\"rels\":{},\"ver\":{},\"ppr\":{:.3},\"rat\":{:.4},\"tot\":{}}}{}",
            r.curve_idx, r.bits, r.n, r.fb_size, r.bl_label, r.bl_size,
            r.harvest_probes, r.merged_relations, r.relations_verified,
            r.probes_per_relation, r.ratio_to_theory, r.total_ops, comma
        ).unwrap();
    }
    writeln!(j, "  ],").unwrap();

    // Test 2 compact percolation rows
    writeln!(j, "  \"panel2_test2_rows\": [").unwrap();
    for (idx, r) in test2_rows.iter().enumerate() {
        let comma = if idx + 1 < test2_rows.len() { "," } else { "" };
        writeln!(
            j,
            "    {{\"c\":{},\"b\":{},\"n\":{},\"vm\":{:.2},\"v\":{},\"eh\":{},\"ph\":{},\"pn\":{:.5},\"lcch\":{:.4},\"b1h\":{},\"lcc3q\":{:.4},\"b13q\":{},\"ver\":{},\"te\":{}}}{}",
            r.curve_idx, r.bits, r.n, r.v_mult, r.v_actual, r.edges_at_half_v,
            r.probes_at_half_v, r.probes_over_n_at_half_v, r.lcc_frac_at_half_v,
            r.beta1_at_half_v, r.lcc_frac_at_3q_v, r.beta1_at_3q_v,
            r.edges_verified, r.total_edges, comma
        ).unwrap();
    }
    writeln!(j, "  ]").unwrap();
    writeln!(j, "}}").unwrap();

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, j).expect("failed to write results.json");
    eprintln!(
        "Wave 79D probe finished in {:.3} s: P1A {}/{} ER graphs, P1B {}/{} F_p* IC + {}/{} rho, P2 {} curves ({} 1LP rels, {} 2LP edges, {} E2E solves)",
        total_wall_s,
        p1a_euler_verified,
        p1a_total_graphs,
        p1b_ic_verified,
        p1b_rows.len() * 3,
        p1b_rho_verified,
        p1b_rows.len(),
        curves.len(),
        t1_verified_rels,
        t2_verified_edges,
        total_rho_verified + e2e_rows.len() * 4
    );
}
