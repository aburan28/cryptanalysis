#![forbid(unsafe_code)]

mod bigint;
mod panel1;
mod panel2;
mod panel3;

use panel1::{run_panel1, Panel1CurveSpec};
use panel2::run_panel2;
use panel3::{run_panel3, Panel3CurveSpec};
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Minimal zero-dependency JSON parser for SEEDS.json
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
enum JsonVal {
    Int(i64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(BTreeMap<String, JsonVal>),
}

impl JsonVal {
    fn as_obj(&self) -> &BTreeMap<String, JsonVal> {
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
    fn as_i64(&self) -> i64 {
        match self {
            JsonVal::Int(v) => *v,
            _ => panic!("expected JSON integer"),
        }
    }
    fn as_u64(&self) -> u64 {
        self.as_i64() as u64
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
            b'-' | b'0'..=b'9' => JsonVal::Int(self.parse_int()),
            other => panic!("unexpected JSON byte {}", other as char),
        }
    }

    fn parse_str(&mut self) -> String {
        assert_eq!(self.bytes[self.pos], b'"');
        self.pos += 1;
        let start = self.pos;
        while self.bytes[self.pos] != b'"' {
            self.pos += 1;
        }
        let s = std::str::from_utf8(&self.bytes[start..self.pos])
            .unwrap()
            .to_string();
        self.pos += 1;
        s
    }

    fn parse_int(&mut self) -> i64 {
        let start = self.pos;
        if self.bytes[self.pos] == b'-' {
            self.pos += 1;
        }
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_digit() {
            self.pos += 1;
        }
        std::str::from_utf8(&self.bytes[start..self.pos])
            .unwrap()
            .parse::<i64>()
            .unwrap()
    }

    fn parse_arr(&mut self) -> JsonVal {
        assert_eq!(self.bytes[self.pos], b'[');
        self.pos += 1;
        let mut out = Vec::new();
        loop {
            self.skip_ws();
            if self.bytes[self.pos] == b']' {
                self.pos += 1;
                return JsonVal::Arr(out);
            }
            out.push(self.parse_val());
            self.skip_ws();
            if self.bytes[self.pos] == b',' {
                self.pos += 1;
            }
        }
    }

    fn parse_obj(&mut self) -> JsonVal {
        assert_eq!(self.bytes[self.pos], b'{');
        self.pos += 1;
        let mut map = BTreeMap::new();
        loop {
            self.skip_ws();
            if self.bytes[self.pos] == b'}' {
                self.pos += 1;
                return JsonVal::Obj(map);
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
    }
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.0".to_string()
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = PathBuf::from(
        "research/prime_field_modular_symbols_conductor_floor_20261225/SEEDS.json",
    );
    let mut out_path = PathBuf::from(
        "research/prime_field_modular_symbols_conductor_floor_20261225/results/measurements.json",
    );
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = PathBuf::from(&args[i]);
            }
            "--out" => {
                i += 1;
                out_path = PathBuf::from(&args[i]);
            }
            other => panic!("unknown argument {other}"),
        }
        i += 1;
    }

    let raw_seeds = fs::read_to_string(&seeds_path)
        .unwrap_or_else(|e| panic!("failed to read {}: {e}", seeds_path.display()));
    let root = JsonParser::new(&raw_seeds).parse_val();
    let obj = root.as_obj();

    let t0 = Instant::now();

    // --- Panel 1 ---
    let p1_obj = obj["panel1"].as_obj();
    let p1_levels: Vec<u64> = p1_obj["levels"].as_arr().iter().map(|v| v.as_u64()).collect();
    let p1_genera: Vec<usize> = p1_obj["expected_genera"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as usize)
        .collect();
    let p1_hecke: Vec<u64> = p1_obj["hecke_primes"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64())
        .collect();
    let p1_curves: Vec<Panel1CurveSpec> = p1_obj["curves"]
        .as_arr()
        .iter()
        .map(|c| {
            let m = c.as_obj();
            Panel1CurveSpec {
                label: m["label"].as_str().to_string(),
                level: m["level"].as_u64(),
                a1: m["a1"].as_i64(),
                a2: m["a2"].as_i64(),
                a3: m["a3"].as_i64(),
                a4: m["a4"].as_i64(),
                a6: m["a6"].as_i64(),
            }
        })
        .collect();

    let t1_start = Instant::now();
    let p1 = run_panel1(&p1_levels, &p1_genera, &p1_hecke, &p1_curves);
    let p1_elapsed = t1_start.elapsed().as_secs_f64();

    // --- Panel 2 ---
    let p2_obj = obj["panel2"].as_obj();
    let seeds_obj = obj["seeds"].as_obj();
    let p2_ladder: Vec<u64> = p2_obj["height_ladder"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64())
        .collect();
    let p2_bits: Vec<u32> = p2_obj["prime_bits"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();

    let t2_start = Instant::now();
    let p2 = run_panel2(
        p2_obj["height_box_max"].as_u64(),
        p2_obj["a_abs_max"].as_i64() as i32,
        p2_obj["b_abs_max"].as_u64() as u32,
        &p2_ladder,
        &p2_bits,
        p2_obj["primes_per_bit"].as_u64() as usize,
        p2_obj["target_curves_per_prime"].as_u64() as usize,
        seeds_obj["panel2_prime_seed"].as_u64(),
        seeds_obj["panel2_target_curve_seed"].as_u64(),
    );
    let p2_elapsed = t2_start.elapsed().as_secs_f64();

    // --- Panel 3 ---
    let p3_obj = obj["panel3"].as_obj();
    let p3_curves: Vec<Panel3CurveSpec> = p3_obj["curves"]
        .as_arr()
        .iter()
        .map(|c| {
            let m = c.as_obj();
            let gens: Vec<(i64, i64)> = m["generators"]
                .as_arr()
                .iter()
                .map(|g| {
                    let ga = g.as_arr();
                    (ga[0].as_i64(), ga[1].as_i64())
                })
                .collect();
            Panel3CurveSpec {
                label: m["label"].as_str().to_string(),
                conductor: m["conductor"].as_u64(),
                rank: m["rank"].as_u64() as usize,
                a1: m["a1"].as_i64(),
                a2: m["a2"].as_i64(),
                a3: m["a3"].as_i64(),
                a4: m["a4"].as_i64(),
                a6: m["a6"].as_i64(),
                generators: gens,
            }
        })
        .collect();
    let p3_c3a_bits: Vec<u32> = p3_obj["control3a_prime_bits"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let p3_t3b_bits: Vec<u32> = p3_obj["target3b_prime_bits"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64() as u32)
        .collect();
    let p3_planted_scalars: Vec<u64> = p3_obj["target3b_planted_scalars"]
        .as_arr()
        .iter()
        .map(|v| v.as_u64())
        .collect();

    let t3_start = Instant::now();
    let p3 = run_panel3(
        &p3_curves,
        &p3_c3a_bits,
        &p3_t3b_bits,
        p3_obj["control3a_max_mult"].as_u64() as usize,
        p3_obj["control3a_rank2_grid_max"].as_i64(),
        p3_obj["target3b_cold_targets_per_curve"].as_u64() as usize,
        &p3_planted_scalars,
        p3_obj["target3b_shifts_per_target"].as_u64() as usize,
        seeds_obj["panel3_prime_seed"].as_u64(),
        seeds_obj["panel3_target_scalar_seed"].as_u64(),
        seeds_obj["panel3_rho_walk_seed"].as_u64(),
    );
    let p3_elapsed = t3_start.elapsed().as_secs_f64();
    let total_elapsed = t0.elapsed().as_secs_f64();

    // Falsifier flags
    let panel1_falsifier = p1.levels_genus_matched != p1.levels_total
        || p1.p1_psi_matched != p1.levels_total
        || p1.hecke_checks_passed != p1.hecke_checks_total;
    let panel2_falsifier = p2.h50_log_slope < 1.05
        || p2.psi_over_sqrtp_log_slope <= 0.30
        || p2.bit17_psi_over_sqrtp <= p2.bit8_psi_over_sqrtp;
    let panel3_falsifier = p3.homomorphism_checks_passed != p3.homomorphism_checks_total
        || p3.planted_bounded_d_recovered != p3.planted_total
        || p3.planted_lll_recovered != p3.planted_total
        || p3.rho_total_verified != p3.rho_total_solves
        || p3.rho_max_aa_drift != 0
        || p3.cold_z_score >= 3.0
        || p3.lift_over_rho_20b <= 1.0;
    let falsifier_triggered = panel1_falsifier || panel2_falsifier || panel3_falsifier;

    // Emit clean structured JSON
    let mut json = String::with_capacity(64 * 1024);
    json.push_str("{\n");
    json.push_str("  \"experiment\": \"PRIME-MODULAR-SYMBOLS-CONDUCTOR-FLOOR-20261225\",\n");
    json.push_str("  \"expspec_id\": \"EXP-PMSCF-001\",\n");
    json.push_str(&format!("  \"elapsed_s\": {},\n", fmt_f64(total_elapsed)));
    json.push_str(&format!("  \"panel1_elapsed_s\": {},\n", fmt_f64(p1_elapsed)));
    json.push_str(&format!("  \"panel2_elapsed_s\": {},\n", fmt_f64(p2_elapsed)));
    json.push_str(&format!("  \"panel3_elapsed_s\": {},\n", fmt_f64(p3_elapsed)));
    json.push_str(&format!("  \"panel1_falsifier\": {panel1_falsifier},\n"));
    json.push_str(&format!("  \"panel2_falsifier\": {panel2_falsifier},\n"));
    json.push_str(&format!("  \"panel3_falsifier\": {panel3_falsifier},\n"));
    json.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));

    // Top-level headline metrics (matching EXP-PMSCF-001.yaml)
    json.push_str(&format!("  \"panel1_levels_genus_matched\": {},\n", p1.levels_genus_matched));
    json.push_str(&format!("  \"panel1_levels_total\": {},\n", p1.levels_total));
    json.push_str(&format!("  \"panel1_p1_psi_matched\": {},\n", p1.p1_psi_matched));
    json.push_str(&format!("  \"panel1_hecke_checks_passed\": {},\n", p1.hecke_checks_passed));
    json.push_str(&format!("  \"panel1_hecke_checks_total\": {},\n", p1.hecke_checks_total));
    json.push_str(&format!(
        "  \"panel1_eichler_shimura_match_rate\": {},\n",
        fmt_f64(p1.eichler_shimura_match_rate)
    ));

    json.push_str(&format!("  \"panel2_height_box_max\": {},\n", p2.height_box_max));
    json.push_str(&format!("  \"panel2_total_minimal_curves\": {},\n", p2.total_minimal_curves));
    json.push_str(&format!("  \"panel2_total_unique_j_q\": {},\n", p2.total_unique_j_q));
    json.push_str(&format!("  \"panel2_primes_total\": {},\n", p2.primes_total));
    json.push_str(&format!("  \"panel2_targets_total\": {},\n", p2.targets_total));
    json.push_str(&format!("  \"panel2_targets_hit_total\": {},\n", p2.targets_hit_total));
    json.push_str(&format!("  \"panel2_h50_log_slope\": {},\n", fmt_f64(p2.h50_log_slope)));
    json.push_str(&format!("  \"panel2_h50_log_r2\": {},\n", fmt_f64(p2.h50_log_r2)));
    json.push_str(&format!("  \"panel2_h_min_log_slope\": {},\n", fmt_f64(p2.h_min_log_slope)));
    json.push_str(&format!("  \"panel2_abs_delta_log_slope\": {},\n", fmt_f64(p2.abs_delta_log_slope)));
    json.push_str(&format!("  \"panel2_rad_min_log_slope\": {},\n", fmt_f64(p2.rad_min_log_slope)));
    json.push_str(&format!("  \"panel2_psi_min_log_slope\": {},\n", fmt_f64(p2.psi_min_log_slope)));
    json.push_str(&format!(
        "  \"panel2_psi_over_sqrtp_log_slope\": {},\n",
        fmt_f64(p2.psi_over_sqrtp_log_slope)
    ));
    json.push_str(&format!("  \"panel2_8b_psi_over_sqrtp\": {},\n", fmt_f64(p2.bit8_psi_over_sqrtp)));
    json.push_str(&format!("  \"panel2_17b_psi_over_sqrtp\": {},\n", fmt_f64(p2.bit17_psi_over_sqrtp)));

    json.push_str(&format!(
        "  \"panel3_total_prime_order_reductions\": {},\n",
        p3.total_prime_order_reductions
    ));
    json.push_str(&format!(
        "  \"panel3_homomorphism_checks_passed\": {},\n",
        p3.homomorphism_checks_passed
    ));
    json.push_str(&format!(
        "  \"panel3_homomorphism_checks_total\": {},\n",
        p3.homomorphism_checks_total
    ));
    json.push_str(&format!(
        "  \"panel3_max_y_den_digits_overall\": {},\n",
        p3.max_y_den_digits_overall
    ));
    json.push_str(&format!(
        "  \"panel3_max_m15_y_den_digits_overall\": {},\n",
        p3.max_m15_y_den_digits_overall
    ));
    json.push_str(&format!("  \"panel3_planted_total\": {},\n", p3.planted_total));
    json.push_str(&format!(
        "  \"panel3_planted_bounded_d_recovered\": {},\n",
        p3.planted_bounded_d_recovered
    ));
    json.push_str(&format!(
        "  \"panel3_planted_lll_recovered\": {},\n",
        p3.planted_lll_recovered
    ));
    json.push_str(&format!(
        "  \"panel3_planted_recovery_rate\": {},\n",
        fmt_f64(p3.planted_recovery_rate)
    ));
    json.push_str(&format!("  \"panel3_cold_targets_total\": {},\n", p3.cold_targets_total));
    json.push_str(&format!("  \"panel3_cold_shifts_total\": {},\n", p3.cold_shifts_total));
    json.push_str(&format!(
        "  \"panel3_cold_bounded_d_hits_total\": {},\n",
        p3.cold_bounded_d_hits_total
    ));
    json.push_str(&format!(
        "  \"panel3_cold_lll_hits_total\": {},\n",
        p3.cold_lll_hits_total
    ));
    json.push_str(&format!("  \"panel3_cold_hits_b_ge_16\": {},\n", p3.cold_hits_b_ge_16));
    json.push_str(&format!(
        "  \"panel3_expected_cold_hits_total\": {},\n",
        fmt_f64(p3.expected_cold_hits_total)
    ));
    json.push_str(&format!("  \"panel3_cold_z_score\": {},\n", fmt_f64(p3.cold_z_score)));
    json.push_str(&format!("  \"panel3_rho_total_solves\": {},\n", p3.rho_total_solves));
    json.push_str(&format!("  \"panel3_rho_total_verified\": {},\n", p3.rho_total_verified));
    json.push_str(&format!("  \"panel3_rho_max_aa_drift\": {},\n", p3.rho_max_aa_drift));
    json.push_str(&format!("  \"panel3_rho_mean_s\": {},\n", fmt_f64(p3.rho_mean_s)));
    json.push_str(&format!("  \"panel3_rho_20b_s\": {},\n", fmt_f64(p3.rho_20b_s)));
    json.push_str(&format!(
        "  \"panel3_lift_expected_20b_s\": {},\n",
        fmt_f64(p3.lift_expected_20b_s)
    ));
    json.push_str(&format!(
        "  \"panel3_lift_over_rho_20b\": {},\n",
        fmt_f64(p3.lift_over_rho_20b)
    ));

    // Panel 1 detailed arrays
    json.push_str("  \"panel1_levels\": [\n");
    for (idx, lr) in p1.levels.iter().enumerate() {
        let comma = if idx + 1 < p1.levels.len() { "," } else { "" };
        let curves_json: Vec<String> = lr.curves.iter().map(|c| format!("\"{c}\"")).collect();
        json.push_str(&format!(
            "    {{\"level\": {}, \"p1_size\": {}, \"expected_psi\": {}, \"dim_m2_plus\": {}, \"dim_s2_plus\": {}, \"expected_genus\": {}, \"num_cusps_plus\": {}, \"hecke_invariance_ok\": {}, \"curves\": [{}], \"checks_passed\": {}, \"checks_total\": {}}}{comma}\n",
            lr.level,
            lr.p1_size,
            lr.expected_psi,
            lr.dim_m2_plus,
            lr.dim_s2_plus,
            lr.expected_genus,
            lr.num_cusps_plus,
            lr.hecke_invariance_ok,
            curves_json.join(", "),
            lr.checks_passed,
            lr.checks_total
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel1_hecke_rows\": [\n");
    for (idx, hr) in p1.hecke_rows.iter().enumerate() {
        let comma = if idx + 1 < p1.hecke_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"curve\": \"{}\", \"level\": {}, \"ell\": {}, \"eigenvalue\": {}, \"frobenius_trace\": {}, \"exact_match\": {}}}{comma}\n",
            hr.curve_label, hr.level, hr.ell, hr.eigenvalue, hr.frobenius_trace, hr.exact_match
        ));
    }
    json.push_str("  ],\n");

    // Panel 2 detailed arrays
    json.push_str("  \"panel2_bit_summaries\": [\n");
    for (idx, bs) in p2.bit_summaries.iter().enumerate() {
        let comma = if idx + 1 < p2.bit_summaries.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"mean_p\": {}, \"mean_h50\": {}, \"mean_h_min\": {}, \"mean_abs_delta_min_h\": {}, \"mean_rad_min_overall\": {}, \"mean_psi_min_overall\": {}, \"psi_over_sqrtp\": {}}}{comma}\n",
            bs.bits,
            fmt_f64(bs.mean_p),
            fmt_f64(bs.mean_h50),
            fmt_f64(bs.mean_h_min),
            fmt_f64(bs.mean_abs_delta_min_h),
            fmt_f64(bs.mean_rad_min_overall),
            fmt_f64(bs.mean_psi_min_overall),
            fmt_f64(bs.psi_over_sqrtp)
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2_prime_summaries\": [\n");
    for (idx, ps) in p2.prime_summaries.iter().enumerate() {
        let comma = if idx + 1 < p2.prime_summaries.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"h50\": {}, \"final_coverage_frac\": {}, \"targets_hit\": {}, \"targets_total\": {}, \"mean_h_min\": {}, \"median_h_min\": {}, \"mean_abs_delta_min_h\": {}, \"mean_rad_min_h\": {}, \"mean_psi_min_h\": {}, \"mean_rad_min_overall\": {}, \"mean_psi_min_overall\": {}, \"psi_min_overall_over_sqrtp\": {}}}{comma}\n",
            ps.bits,
            ps.p,
            ps.h50,
            fmt_f64(ps.final_coverage_frac),
            ps.targets_hit,
            ps.targets_total,
            fmt_f64(ps.mean_h_min),
            fmt_f64(ps.median_h_min),
            fmt_f64(ps.mean_abs_delta_min_h),
            fmt_f64(ps.mean_rad_min_h),
            fmt_f64(ps.mean_psi_min_h),
            fmt_f64(ps.mean_rad_min_overall),
            fmt_f64(ps.mean_psi_min_overall),
            fmt_f64(ps.psi_min_overall_over_sqrtp)
        ));
    }
    json.push_str("  ],\n");

    // Representative coverage ladders (first prime of 10b, 13b, 16b, 17b) for plotting
    json.push_str("  \"panel2_coverage_curves\": [\n");
    let cov_picks: Vec<&panel2::PrimeLiftSummary> = [10u32, 13, 15, 17]
        .iter()
        .filter_map(|&b| p2.prime_summaries.iter().find(|s| s.bits == b))
        .collect();
    for (idx, ps) in cov_picks.iter().enumerate() {
        let comma = if idx + 1 < cov_picks.len() { "," } else { "" };
        let pts: Vec<String> = ps
            .coverage_ladder
            .iter()
            .map(|pt| {
                format!(
                    "{{\"h_max\": {}, \"unique_j_q\": {}, \"covered_fp\": {}, \"coverage_frac\": {}}}",
                    pt.h_max,
                    pt.unique_j_q,
                    pt.covered_fp,
                    fmt_f64(pt.coverage_frac)
                )
            })
            .collect();
        json.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"ladder\": [{}]}}{comma}\n",
            ps.bits,
            ps.p,
            pts.join(", ")
        ));
    }
    json.push_str("  ],\n");

    // Panel 3 detailed arrays
    json.push_str("  \"panel3_control3a_curves\": [\n");
    for (idx, cr) in p3.control3a_curves.iter().enumerate() {
        let comma = if idx + 1 < p3.control3a_curves.len() { "," } else { "" };
        let samp_str: Vec<String> = cr
            .samples
            .iter()
            .map(|s| {
                format!(
                    "{{\"m\": {}, \"h_naive_x\": {}, \"x_den_digits\": {}, \"y_den_digits\": {}}}",
                    s.m,
                    fmt_f64(s.h_naive_x),
                    s.x_den_digits,
                    s.y_den_digits
                )
            })
            .collect();
        json.push_str(&format!(
            "    {{\"label\": \"{}\", \"conductor\": {}, \"rank\": {}, \"max_mult\": {}, \"h_hat_est\": {}, \"log_h_vs_log_m_slope\": {}, \"m15_x_den_digits\": {}, \"m15_y_den_digits\": {}, \"max_m_x_den_digits\": {}, \"max_m_y_den_digits\": {}, \"p2_m15_y_den_digits\": {}, \"homomorphism_checks_passed\": {}, \"homomorphism_checks_total\": {}, \"samples\": [{}]}}{comma}\n",
            cr.label,
            cr.conductor,
            cr.rank,
            cr.max_mult,
            fmt_f64(cr.h_hat_est),
            fmt_f64(cr.log_h_vs_log_m_slope),
            cr.m15_x_den_digits,
            cr.m15_y_den_digits,
            cr.max_m_x_den_digits,
            cr.max_m_y_den_digits,
            cr.p2_m15_y_den_digits,
            cr.homomorphism_checks_passed,
            cr.homomorphism_checks_total,
            samp_str.join(", ")
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel3_target3b_bit_summaries\": [\n");
    for (idx, bs) in p3.target3b_bit_summaries.iter().enumerate() {
        let comma = if idx + 1 < p3.target3b_bit_summaries.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"instances\": {}, \"cold_shifts_total\": {}, \"cold_hits_total\": {}, \"expected_cold_hits_total\": {}, \"mean_m_ball\": {}, \"mean_rho_s\": {}, \"mean_lift_expected_s\": {}, \"lift_over_rho_ratio\": {}}}{comma}\n",
            bs.bits,
            bs.instances,
            bs.cold_shifts_total,
            bs.cold_hits_total,
            fmt_f64(bs.expected_cold_hits_total),
            fmt_f64(bs.mean_m_ball),
            fmt_f64(bs.mean_rho_s),
            fmt_f64(bs.mean_lift_expected_s),
            fmt_f64(bs.lift_over_rho_ratio)
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel3_target3b_instances\": [\n");
    for (idx, inst) in p3.target3b_instances.iter().enumerate() {
        let comma = if idx + 1 < p3.target3b_instances.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"label\": \"{}\", \"conductor\": {}, \"rank\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"d_max\": {}, \"m_ball_dmax\": {}, \"planted_total\": {}, \"planted_bounded_d_hits\": {}, \"planted_lll_hits\": {}, \"cold_targets\": {}, \"cold_shifts_total\": {}, \"cold_bounded_d_hits\": {}, \"cold_lll_hits\": {}, \"expected_cold_hits\": {}, \"rho_verified\": {}, \"rho_aa_drift\": {}, \"rho_mean_s\": {}, \"lift_expected_s\": {}, \"lift_over_rho_ratio\": {}}}{comma}\n",
            inst.label,
            inst.conductor,
            inst.rank,
            inst.bits,
            inst.p,
            inst.order,
            inst.d_max,
            inst.m_ball_dmax,
            inst.planted_total,
            inst.planted_bounded_d_hits,
            inst.planted_lll_hits,
            inst.cold_targets,
            inst.cold_shifts_total,
            inst.cold_bounded_d_hits,
            inst.cold_lll_hits,
            fmt_f64(inst.expected_cold_hits),
            inst.rho_verified,
            inst.rho_aa_drift,
            fmt_f64(inst.rho_mean_s),
            fmt_f64(inst.lift_expected_s),
            fmt_f64(inst.lift_over_rho_ratio)
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    fs::write(&out_path, &json).expect("write measurements JSON");

    println!(
        "DONE elapsed={:.3}s (p1={:.3}s p2={:.3}s p3={:.3}s) falsifier={} | P1: genera={}/{} hecke={}/{} | P2: unique_j={} H50_slope={:.4} psi/sqrtp_17b={:.2} | P3: homo={}/{} planted={}/{} cold_hits={}/{} (exp={:.2}, z={:.2}) rho={}/{} S20={:.3} lift/rho_20b={:.2}x",
        total_elapsed,
        p1_elapsed,
        p2_elapsed,
        p3_elapsed,
        falsifier_triggered,
        p1.levels_genus_matched,
        p1.levels_total,
        p1.hecke_checks_passed,
        p1.hecke_checks_total,
        p2.total_unique_j_q,
        p2.h50_log_slope,
        p2.bit17_psi_over_sqrtp,
        p3.homomorphism_checks_passed,
        p3.homomorphism_checks_total,
        p3.planted_bounded_d_recovered.min(p3.planted_lll_recovered),
        p3.planted_total,
        p3.cold_bounded_d_hits_total,
        p3.cold_shifts_total,
        p3.expected_cold_hits_total,
        p3.cold_z_score,
        p3.rho_total_verified,
        p3.rho_total_solves,
        p3.rho_20b_s,
        p3.lift_over_rho_20b
    );
}

#[cfg(test)]
mod tests {
    use super::bigint::{BigInt, BigRat};
    use super::panel1::{
        dedekind_psi, enumerate_p1, frobenius_trace_general_weierstrass, heilbronn_merel_matrices,
        ManinSpacePlus, Panel1CurveSpec,
    };
    use super::panel3::{rat_add, Panel3CurveSpec, RatPoint};

    #[test]
    fn test_bigint_div_and_isqrt() {
        let a = BigInt::from_i128(123_456_789_012_345_678_901_234_567_890i128);
        let b = BigInt::from_i128(987_654_321_098i128);
        let (q, r) = BigInt::div_rem_mag(&a, &b);
        assert_eq!(q.mul(&b).add(&r), a);
        assert!(r < b);
        let sq = a.mul(&a);
        assert_eq!(sq.exact_isqrt(), Some(a.clone()));
        assert_eq!(sq.add(&BigInt::one()).exact_isqrt(), None);
    }

    #[test]
    fn test_p1_cardinality_and_psi() {
        for n in [11u64, 14, 15, 17, 19, 20, 21, 32, 37] {
            let p1 = enumerate_p1(n);
            assert_eq!(p1.len() as u64, dedekind_psi(n));
        }
    }

    #[test]
    fn test_heilbronn_merel_l2() {
        let m2 = heilbronn_merel_matrices(2);
        assert_eq!(m2.len(), 4);
        for m in m2 {
            assert_eq!(m[0] * m[3] - m[1] * m[2], 2);
            assert!(m[0] > m[1] && m[1] >= 0);
            assert!(m[3] > m[2] && m[2] >= 0);
        }
    }

    #[test]
    fn test_manin_level_11_eichler_shimura() {
        let space = ManinSpacePlus::build(11);
        assert_eq!(space.p1.len(), 12);
        assert_eq!(space.s2_basis.len(), 1);
        let c11 = Panel1CurveSpec {
            label: "11a1".to_string(),
            level: 11,
            a1: 0,
            a2: -1,
            a3: 1,
            a4: -10,
            a6: -20,
        };
        for ell in [2u64, 3, 5, 7, 13, 17, 19, 23, 29, 31] {
            let t = space.hecke_matrix_on_s2(ell).expect("T_ell preserves S_2+");
            let eig = t[0][0].to_i64().unwrap();
            let a_ell = frobenius_trace_general_weierstrass(&c11, ell);
            assert_eq!(eig, a_ell, "11a1 mismatch at ell={ell}");
        }
    }

    #[test]
    fn test_manin_level_37_genus_2() {
        let space = ManinSpacePlus::build(37);
        assert_eq!(space.p1.len(), 38);
        assert_eq!(space.s2_basis.len(), 2);
        let t2 = space.hecke_matrix_on_s2(2).expect("T_2 preserves S_2+");
        let tr = t2[0][0].add(&t2[1][1]).to_i64().unwrap();
        let det = t2[0][0]
            .mul(&t2[1][1])
            .sub(&t2[0][1].mul(&t2[1][0]))
            .to_i64()
            .unwrap();
        // a_2(37a1) = -2, a_2(37b1) = 0 -> trace = -2, det = 0
        assert_eq!(tr, -2);
        assert_eq!(det, 0);
    }

    #[test]
    fn test_37a1_exact_rational_multiples() {
        let spec = Panel3CurveSpec {
            label: "37a1".to_string(),
            conductor: 37,
            rank: 1,
            a1: 0,
            a2: 0,
            a3: 1,
            a4: -1,
            a6: 0,
            generators: vec![(0, 0)],
        };
        let p0 = RatPoint::Affine(BigRat::from_i64(0), BigRat::from_i64(0));
        let p2 = rat_add(&spec, &p0, &p0);
        assert_eq!(p2, RatPoint::Affine(BigRat::from_i64(1), BigRat::from_i64(0)));
        let p3 = rat_add(&spec, &p2, &p0);
        assert_eq!(p3, RatPoint::Affine(BigRat::from_i64(-1), BigRat::from_i64(-1)));
        let p4 = rat_add(&spec, &p3, &p0);
        assert_eq!(p4, RatPoint::Affine(BigRat::from_i64(2), BigRat::from_i64(-3)));
        let p5 = rat_add(&spec, &p4, &p0);
        assert_eq!(
            p5,
            RatPoint::Affine(
                BigRat::new(BigInt::from_i64(1), BigInt::from_i64(4)),
                BigRat::new(BigInt::from_i64(-5), BigInt::from_i64(8))
            )
        );
    }
}
