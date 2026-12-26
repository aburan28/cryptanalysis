#![forbid(unsafe_code)]

use prime_hgj_ss::{
    ols_fit, run_panel1a, run_panel1b, run_panel2a, run_panel2b, run_panel3, OlsFit,
};
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// Minimal zero-dependency JSON parser sufficient for SEEDS.json
#[derive(Debug, Clone)]
enum JVal {
    Num(f64),
    Str(String),
    Arr(Vec<JVal>),
    Obj(HashMap<String, JVal>),
}

struct Parser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> Parser<'a> {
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

    fn parse_val(&mut self) -> JVal {
        self.skip_ws();
        match self.bytes[self.pos] {
            b'{' => self.parse_obj(),
            b'[' => self.parse_arr(),
            b'"' => JVal::Str(self.parse_str()),
            _ => self.parse_num(),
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
            .expect("utf8")
            .to_string();
        self.pos += 1;
        s
    }

    fn parse_num(&mut self) -> JVal {
        let start = self.pos;
        while self.pos < self.bytes.len()
            && (self.bytes[self.pos].is_ascii_digit()
                || matches!(self.bytes[self.pos], b'-' | b'+' | b'.' | b'e' | b'E'))
        {
            self.pos += 1;
        }
        let s = std::str::from_utf8(&self.bytes[start..self.pos]).expect("num utf8");
        JVal::Num(s.parse::<f64>().expect("valid number"))
    }

    fn parse_arr(&mut self) -> JVal {
        assert_eq!(self.bytes[self.pos], b'[');
        self.pos += 1;
        let mut out = Vec::new();
        loop {
            self.skip_ws();
            if self.bytes[self.pos] == b']' {
                self.pos += 1;
                break;
            }
            out.push(self.parse_val());
            self.skip_ws();
            if self.bytes[self.pos] == b',' {
                self.pos += 1;
            }
        }
        JVal::Arr(out)
    }

    fn parse_obj(&mut self) -> JVal {
        assert_eq!(self.bytes[self.pos], b'{');
        self.pos += 1;
        let mut map = HashMap::new();
        loop {
            self.skip_ws();
            if self.bytes[self.pos] == b'}' {
                self.pos += 1;
                break;
            }
            let k = self.parse_str();
            self.skip_ws();
            assert_eq!(self.bytes[self.pos], b':');
            self.pos += 1;
            let v = self.parse_val();
            map.insert(k, v);
            self.skip_ws();
            if self.bytes[self.pos] == b',' {
                self.pos += 1;
            }
        }
        JVal::Obj(map)
    }
}

impl JVal {
    fn as_obj(&self) -> &HashMap<String, JVal> {
        match self {
            JVal::Obj(m) => m,
            _ => panic!("expected object"),
        }
    }
    fn as_u64(&self) -> u64 {
        match self {
            JVal::Num(x) => *x as u64,
            _ => panic!("expected number"),
        }
    }
    fn as_f64(&self) -> f64 {
        match self {
            JVal::Num(x) => *x,
            _ => panic!("expected float"),
        }
    }
    fn as_u32_vec(&self) -> Vec<u32> {
        match self {
            JVal::Arr(v) => v.iter().map(|x| x.as_u64() as u32).collect(),
            _ => panic!("expected array"),
        }
    }
    fn as_f64_vec(&self) -> Vec<f64> {
        match self {
            JVal::Arr(v) => v.iter().map(|x| x.as_f64()).collect(),
            _ => panic!("expected float array"),
        }
    }
    fn as_str(&self) -> &str {
        match self {
            JVal::Str(s) => s,
            _ => panic!("expected string"),
        }
    }
}

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6}}}",
        fit.n, fit.slope, fit.intercept, fit.r2, fit.se_slope, fit.ci95_low, fit.ci95_high
    )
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
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let raw_seeds = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let root = Parser::new(&raw_seeds).parse_val();
    let obj = root.as_obj();
    let study_id = obj["study_id"].as_str().to_string();
    let streams = obj["streams"].as_obj();

    let t_total = Instant::now();

    // Panel 1A
    let p1a_bits = obj["panel1a_subset_sum_bits"].as_u32_vec();
    let p1a_params = obj["panel1a_params"].as_obj();
    let p1a_rows = run_panel1a(
        &p1a_bits,
        p1a_params["instances_per_bit"].as_u64() as usize,
        p1a_params["wagner_list_multiplier"].as_f64(),
        streams["panel1a_subset_sum"].as_u64(),
        streams["panel1a_wagner"].as_u64(),
    );

    // Panel 1B
    let p1b_bits = obj["panel1b_curve_bits"].as_u32_vec();
    let p1b_params = obj["panel1b_params"].as_obj();
    let p1b_rows = run_panel1b(
        &p1b_bits,
        p1b_params["rho_walk_width"].as_u64() as usize,
        streams["panel1b_low_hw_curves"].as_u64(),
        streams["panel1b_low_hw_targets"].as_u64(),
        streams["panel1b_rho_walks"].as_u64(),
    );

    // Panel 2A
    let p2a_bits = obj["panel2a_curve_bits"].as_u32_vec();
    let p2a_params = obj["panel2a_params"].as_obj();
    let p2a = run_panel2a(
        &p2a_bits,
        p2a_params["tuples_per_curve"].as_u64() as usize,
        &p2a_params["filter_bit_widths"].as_u32_vec(),
        streams["panel2a_curves"].as_u64(),
        streams["panel2a_tuples"].as_u64(),
    );

    // Panel 2B
    let p2b_bits = obj["panel2b_curve_bits"].as_u32_vec();
    let p2b_params = obj["panel2b_params"].as_obj();
    let (p2b_cliff, p2b_naf) = run_panel2b(
        &p2b_bits,
        &p2b_params["weight_ratios"].as_f64_vec(),
        &p2b_params["naf_exhaustive_bits"].as_u32_vec(),
        streams["panel2b_curves"].as_u64(),
        streams["panel2b_targets"].as_u64(),
    );

    // Panel 3
    let p3_bits = obj["panel3_curve_bits"].as_u32_vec();
    let p3_params = obj["panel3_params"].as_obj();
    let p3_rows = run_panel3(
        &p3_bits,
        p3_params["rho_walk_width"].as_u64() as usize,
        p3_params["rho_targets_per_curve"].as_u64() as usize,
        streams["panel3_curves"].as_u64(),
        streams["panel3_targets"].as_u64(),
        streams["panel3_rho_walks"].as_u64(),
    );

    let total_wall_s = t_total.elapsed().as_secs_f64();

    // ---- Summaries & OLS fits ----
    // Panel 1A OLS
    let p1a_x: Vec<f64> = p1a_rows.iter().map(|r| r.bits as f64).collect();
    let p1a_mitm_ols = ols_fit(
        &p1a_x,
        &p1a_rows
            .iter()
            .map(|r| (r.mitm_ops as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p1a_hgj_ols = ols_fit(
        &p1a_x,
        &p1a_rows
            .iter()
            .map(|r| (r.hgj_ops as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p1a_wag_ols = ols_fit(
        &p1a_x,
        &p1a_rows
            .iter()
            .map(|r| (r.wagner_ops as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p1a_28: Vec<_> = p1a_rows.iter().filter(|r| r.bits == 28).collect();
    let p1a_28_mitm_mean =
        p1a_28.iter().map(|r| r.mitm_ops as f64).sum::<f64>() / p1a_28.len() as f64;
    let p1a_28_hgj_mean =
        p1a_28.iter().map(|r| r.hgj_ops as f64).sum::<f64>() / p1a_28.len() as f64;
    let p1a_28_wag_mean =
        p1a_28.iter().map(|r| r.wagner_ops as f64).sum::<f64>() / p1a_28.len() as f64;

    // Panel 1B OLS
    let p1b_x: Vec<f64> = p1b_rows.iter().map(|r| (r.order as f64).log2()).collect();
    let p1b_h2_ols = ols_fit(
        &p1b_x,
        &p1b_rows
            .iter()
            .map(|r| (r.h2_gops as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p1b_h4_bal_ols = ols_fit(
        &p1b_x,
        &p1b_rows
            .iter()
            .map(|r| (r.h4_bal_gops as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p1b_h4_unc_ols = ols_fit(
        &p1b_x,
        &p1b_rows
            .iter()
            .map(|r| (r.h4_unc_gops as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p1b_rho_ols = ols_fit(
        &p1b_x,
        &p1b_rows
            .iter()
            .map(|r| (r.rho_gops as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p1b_32: Vec<_> = p1b_rows.iter().filter(|r| r.bits == 32).collect();
    let p1b_32_h2_mean =
        p1b_32.iter().map(|r| r.h2_gops as f64).sum::<f64>() / p1b_32.len() as f64;
    let p1b_32_h4_bal_mean =
        p1b_32.iter().map(|r| r.h4_bal_gops as f64).sum::<f64>() / p1b_32.len() as f64;
    let p1b_32_h4_unc_mean =
        p1b_32.iter().map(|r| r.h4_unc_gops as f64).sum::<f64>() / p1b_32.len() as f64;
    let p1b_32_rho_mean =
        p1b_32.iter().map(|r| r.rho_gops as f64).sum::<f64>() / p1b_32.len() as f64;

    // Panel 2B OLS per density
    let densities = p2b_params["weight_ratios"].as_f64_vec();
    let mut p2b_density_ols = Vec::new();
    for &rho in &densities {
        let sub: Vec<_> = p2b_cliff
            .iter()
            .filter(|r| (r.density - rho).abs() < 1e-6)
            .collect();
        let xs: Vec<f64> = sub.iter().map(|r| (r.order as f64).log2()).collect();
        let ys: Vec<f64> = sub.iter().map(|r| (r.gops as f64).log2()).collect();
        let ys_th: Vec<f64> = sub.iter().map(|r| (r.theory_lists as f64).log2()).collect();
        p2b_density_ols.push((rho, ols_fit(&xs, &ys), ols_fit(&xs, &ys_th)));
    }

    // Panel 3 OLS (ops and RAM)
    let p3_x: Vec<f64> = p3_rows.iter().map(|r| (r.order as f64).log2()).collect();
    let p3_bsgs_gops_ols = ols_fit(
        &p3_x,
        &p3_rows
            .iter()
            .map(|r| r.bsgs_mean_gops.log2())
            .collect::<Vec<_>>(),
    );
    let p3_bsgs_ram_ols = ols_fit(
        &p3_x,
        &p3_rows
            .iter()
            .map(|r| (r.bsgs_ram_bytes as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p3_ss_ec_gops_ols = ols_fit(
        &p3_x,
        &p3_rows
            .iter()
            .map(|r| r.ss_ec_mean_gops.log2())
            .collect::<Vec<_>>(),
    );
    let p3_ss_ec_ram_ols = ols_fit(
        &p3_x,
        &p3_rows
            .iter()
            .map(|r| (r.ss_ec_ram_bytes as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p3_ss_zmod_ops_ols = ols_fit(
        &p3_x,
        &p3_rows
            .iter()
            .map(|r| r.ss_zmod_mean_ops.log2())
            .collect::<Vec<_>>(),
    );
    let p3_ss_zmod_ram_ols = ols_fit(
        &p3_x,
        &p3_rows
            .iter()
            .map(|r| (r.ss_zmod_ram_bytes as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p3_rho_gops_ols = ols_fit(
        &p3_x,
        &p3_rows
            .iter()
            .map(|r| r.rho_mean_gops.log2())
            .collect::<Vec<_>>(),
    );
    let p3_rho_ram_ols = ols_fit(
        &p3_x,
        &p3_rows
            .iter()
            .map(|r| (r.rho_ram_bytes as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p3_20: Vec<_> = p3_rows.iter().filter(|r| r.bits == 20).collect();
    let p3_20_bsgs_gops =
        p3_20.iter().map(|r| r.bsgs_mean_gops).sum::<f64>() / p3_20.len() as f64;
    let p3_20_bsgs_ram =
        p3_20.iter().map(|r| r.bsgs_ram_bytes as f64).sum::<f64>() / p3_20.len() as f64;
    let p3_20_ss_ec_gops =
        p3_20.iter().map(|r| r.ss_ec_mean_gops).sum::<f64>() / p3_20.len() as f64;
    let p3_20_ss_ec_ram =
        p3_20.iter().map(|r| r.ss_ec_ram_bytes as f64).sum::<f64>() / p3_20.len() as f64;
    let p3_20_ss_zmod_ops =
        p3_20.iter().map(|r| r.ss_zmod_mean_ops).sum::<f64>() / p3_20.len() as f64;
    let p3_20_ss_zmod_ram =
        p3_20.iter().map(|r| r.ss_zmod_ram_bytes as f64).sum::<f64>() / p3_20.len() as f64;
    let p3_20_rho_gops =
        p3_20.iter().map(|r| r.rho_mean_gops).sum::<f64>() / p3_20.len() as f64;
    let p3_20_rho_ram =
        p3_20.iter().map(|r| r.rho_ram_bytes as f64).sum::<f64>() / p3_20.len() as f64;

    let p3_ss_ec_loses_to_rho_16_20 = p3_rows
        .iter()
        .filter(|r| r.bits >= 16)
        .filter(|r| r.ss_ec_mean_gops > r.rho_mean_gops && r.ss_ec_ram_bytes > r.rho_ram_bytes)
        .count();
    let p3_curves_16_20 = p3_rows.iter().filter(|r| r.bits >= 16).count();

    // ---- Emit JSON ----
    let mut j = String::with_capacity(65536);
    j.push_str("{\n");
    j.push_str(&format!("  \"study_id\": \"{}\",\n", study_id));
    j.push_str(&format!("  \"total_wall_s\": {:.6},\n", total_wall_s));

    // panel1a_summary
    j.push_str("  \"panel1a_summary\": {\n");
    j.push_str(&format!("    \"total_instances\": {},\n", p1a_rows.len()));
    j.push_str(&format!(
        "    \"mitm_verified\": {},\n",
        p1a_rows.iter().filter(|r| r.mitm_verified).count()
    ));
    j.push_str(&format!(
        "    \"hgj_verified\": {},\n",
        p1a_rows.iter().filter(|r| r.hgj_verified).count()
    ));
    j.push_str(&format!(
        "    \"wagner_verified\": {},\n",
        p1a_rows.iter().filter(|r| r.wagner_verified).count()
    ));
    j.push_str(&format!("    \"mitm_ops_ols\": {},\n", fmt_ols(&p1a_mitm_ols)));
    j.push_str(&format!("    \"hgj_ops_ols\": {},\n", fmt_ols(&p1a_hgj_ols)));
    j.push_str(&format!(
        "    \"wagner_ops_ols\": {},\n",
        fmt_ols(&p1a_wag_ols)
    ));
    j.push_str(&format!("    \"bits_28_mitm_mean_ops\": {:.2},\n", p1a_28_mitm_mean));
    j.push_str(&format!("    \"bits_28_hgj_mean_ops\": {:.2},\n", p1a_28_hgj_mean));
    j.push_str(&format!("    \"bits_28_wagner_mean_ops\": {:.2},\n", p1a_28_wag_mean));
    j.push_str(&format!(
        "    \"bits_28_hgj_speedup_vs_mitm\": {:.4},\n",
        p1a_28_mitm_mean / p1a_28_hgj_mean
    ));
    j.push_str(&format!(
        "    \"bits_28_wagner_speedup_vs_mitm\": {:.4}\n",
        p1a_28_mitm_mean / p1a_28_wag_mean
    ));
    j.push_str("  },\n");

    // panel1a_rows
    j.push_str("  \"panel1a_rows\": [\n");
    for (idx, r) in p1a_rows.iter().enumerate() {
        let comma = if idx + 1 < p1a_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\":{},\"instance\":{},\"mitm_ops\":{},\"mitm_ms\":{:.4},\"mitm_verified\":{},\"hgj_ops\":{},\"hgj_ms\":{:.4},\"hgj_trials\":{},\"hgj_r_bits\":{},\"hgj_verified\":{},\"wagner_ops\":{},\"wagner_ms\":{:.4},\"wagner_r_bits\":{},\"wagner_verified\":{}}}{}\n",
            r.bits, r.instance_idx, r.mitm_ops, r.mitm_ms, r.mitm_verified,
            r.hgj_ops, r.hgj_ms, r.hgj_trials, r.hgj_r_bits, r.hgj_verified,
            r.wagner_ops, r.wagner_ms, r.wagner_r_bits, r.wagner_verified, comma
        ));
    }
    j.push_str("  ],\n");

    // panel1b_summary
    j.push_str("  \"panel1b_summary\": {\n");
    j.push_str(&format!("    \"total_curves\": {},\n", p1b_rows.len()));
    j.push_str(&format!(
        "    \"h2_verified\": {},\n",
        p1b_rows.iter().filter(|r| r.h2_verified).count()
    ));
    j.push_str(&format!(
        "    \"h4_bal_verified\": {},\n",
        p1b_rows.iter().filter(|r| r.h4_bal_verified).count()
    ));
    j.push_str(&format!(
        "    \"h4_unc_verified\": {},\n",
        p1b_rows.iter().filter(|r| r.h4_unc_verified).count()
    ));
    j.push_str(&format!(
        "    \"rho_verified\": {},\n",
        p1b_rows.iter().filter(|r| r.rho_verified).count()
    ));
    j.push_str(&format!("    \"h2_gops_ols\": {},\n", fmt_ols(&p1b_h2_ols)));
    j.push_str(&format!(
        "    \"h4_bal_gops_ols\": {},\n",
        fmt_ols(&p1b_h4_bal_ols)
    ));
    j.push_str(&format!(
        "    \"h4_unc_gops_ols\": {},\n",
        fmt_ols(&p1b_h4_unc_ols)
    ));
    j.push_str(&format!("    \"rho_gops_ols\": {},\n", fmt_ols(&p1b_rho_ols)));
    j.push_str(&format!("    \"bits_32_h2_mean_gops\": {:.2},\n", p1b_32_h2_mean));
    j.push_str(&format!(
        "    \"bits_32_h4_bal_mean_gops\": {:.2},\n",
        p1b_32_h4_bal_mean
    ));
    j.push_str(&format!(
        "    \"bits_32_h4_unc_mean_gops\": {:.2},\n",
        p1b_32_h4_unc_mean
    ));
    j.push_str(&format!("    \"bits_32_rho_mean_gops\": {:.2},\n", p1b_32_rho_mean));
    j.push_str(&format!(
        "    \"bits_32_speedup_h2_vs_rho\": {:.2},\n",
        p1b_32_rho_mean / p1b_32_h2_mean
    ));
    j.push_str(&format!(
        "    \"bits_32_speedup_h4_bal_vs_rho\": {:.2},\n",
        p1b_32_rho_mean / p1b_32_h4_bal_mean
    ));
    j.push_str(&format!(
        "    \"bits_32_speedup_h4_unc_vs_rho\": {:.2}\n",
        p1b_32_rho_mean / p1b_32_h4_unc_mean
    ));
    j.push_str("  },\n");

    // panel1b_rows
    j.push_str("  \"panel1b_rows\": [\n");
    for (idx, r) in p1b_rows.iter().enumerate() {
        let comma = if idx + 1 < p1b_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"order\":{},\"h2_gops\":{},\"h2_ops30\":{},\"h2_verified\":{},\"h4_bal_gops\":{},\"h4_bal_ops30\":{},\"h4_bal_ms\":{:.4},\"h4_bal_verified\":{},\"h4_unc_gops\":{},\"h4_unc_ops30\":{},\"h4_unc_trials\":{},\"h4_unc_verified\":{},\"rho_gops\":{},\"rho_ops30\":{},\"rho_ms\":{:.4},\"rho_verified\":{},\"speedup_bal_vs_rho\":{:.2},\"speedup_unc_vs_rho\":{:.2}}}{}\n",
            r.bits, r.p, r.order, r.h2_gops, r.h2_ops30, r.h2_verified,
            r.h4_bal_gops, r.h4_bal_ops30, r.h4_bal_ms, r.h4_bal_verified,
            r.h4_unc_gops, r.h4_unc_ops30, r.h4_unc_trials, r.h4_unc_verified,
            r.rho_gops, r.rho_ops30, r.rho_ms, r.rho_verified,
            r.speedup_bal_vs_rho, r.speedup_unc_vs_rho, comma
        ));
    }
    j.push_str("  ],\n");

    // panel2a_summary
    j.push_str("  \"panel2a_summary\": {\n");
    j.push_str(&format!("    \"num_curves\": {},\n", p2a.num_curves));
    j.push_str(&format!(
        "    \"tuples_per_curve\": {},\n",
        p2a.tuples_per_curve
    ));
    j.push_str(&format!("    \"total_tuples\": {},\n", p2a.total_tuples));
    j.push_str(&format!("    \"verified_tuples\": {},\n", p2a.verified_tuples));
    j.push_str(&format!("    \"max_abs_z_ec\": {:.4},\n", p2a.max_abs_z_ec));
    j.push_str(&format!(
        "    \"max_curve_abs_z_ec\": {:.4},\n",
        p2a.max_curve_abs_z_ec
    ));
    j.push_str(&format!(
        "    \"max_mi_corrected_ec\": {:.6},\n",
        p2a.max_mi_corrected_ec
    ));
    j.push_str("    \"cells\": [\n");
    for (idx, c) in p2a.cells.iter().enumerate() {
        let comma = if idx + 1 < p2a.cells.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"filter\":\"{}\",\"r_bits\":{},\"buckets\":{},\"total_tuples\":{},\"ec_hits\":{},\"ec_hit_rate\":{:.6},\"null_rate\":{:.6},\"ec_z_score\":{:.4},\"ec_mi_plugin_bits\":{:.6},\"ec_mi_corrected_bits\":{:.6},\"zmod_hits\":{},\"zmod_hit_rate\":{:.6},\"zmod_mi_bits\":{:.6},\"zmod_reduction_factor\":{:.1}}}{}\n",
            c.filter_name, c.r_bits, c.buckets, c.total_tuples,
            c.ec_hits, c.ec_hit_rate, c.null_rate, c.ec_z_score,
            c.ec_mi_plugin_bits, c.ec_mi_corrected_bits,
            c.zmod_hits, c.zmod_hit_rate, c.zmod_mi_bits, c.zmod_reduction_factor, comma
        ));
    }
    j.push_str("    ]\n");
    j.push_str("  },\n");

    // panel2b_summary
    j.push_str("  \"panel2b_summary\": {\n");
    j.push_str(&format!("    \"total_cliff_solves\": {},\n", p2b_cliff.len()));
    j.push_str(&format!(
        "    \"verified_cliff_solves\": {},\n",
        p2b_cliff.iter().filter(|r| r.verified).count()
    ));
    j.push_str("    \"density_ols\": [\n");
    for (idx, (rho, fit_g, fit_th)) in p2b_density_ols.iter().enumerate() {
        let comma = if idx + 1 < p2b_density_ols.len() {
            ","
        } else {
            ""
        };
        j.push_str(&format!(
            "      {{\"density\":{:.6},\"gops_ols\":{},\"theory_lists_ols\":{}}}{}\n",
            rho,
            fmt_ols(fit_g),
            fmt_ols(fit_th),
            comma
        ));
    }
    j.push_str("    ],\n");
    j.push_str("    \"naf_audit\": [\n");
    for (idx, r) in p2b_naf.iter().enumerate() {
        let comma = if idx + 1 < p2b_naf.len() { "," } else { "" };
        j.push_str(&format!(
            "      {{\"bits\":{},\"order\":{},\"total_checked\":{},\"unique_nafs\":{},\"collisions\":{},\"roundtrip_verified\":{},\"nonadj_verified\":{},\"mean_naf_weight\":{:.4},\"mean_naf_weight_ratio\":{:.6},\"mean_bin_weight_ratio\":{:.6}}}{}\n",
            r.bits, r.order, r.total_checked, r.unique_nafs, r.collisions,
            r.roundtrip_verified, r.nonadj_verified, r.mean_naf_weight,
            r.mean_naf_weight_ratio, r.mean_bin_weight_ratio, comma
        ));
    }
    j.push_str("    ]\n");
    j.push_str("  },\n");

    // panel3_summary
    let total_p3_targets: usize = p3_rows.iter().map(|r| r.targets_per_curve).sum();
    j.push_str("  \"panel3_summary\": {\n");
    j.push_str(&format!("    \"total_curves\": {},\n", p3_rows.len()));
    j.push_str(&format!("    \"total_targets\": {},\n", total_p3_targets));
    j.push_str(&format!(
        "    \"bsgs_verified\": {},\n",
        p3_rows.iter().map(|r| r.bsgs_verified).sum::<usize>()
    ));
    j.push_str(&format!(
        "    \"ss_ec_verified\": {},\n",
        p3_rows.iter().map(|r| r.ss_ec_verified).sum::<usize>()
    ));
    j.push_str(&format!(
        "    \"ss_zmod_verified\": {},\n",
        p3_rows.iter().map(|r| r.ss_zmod_verified).sum::<usize>()
    ));
    j.push_str(&format!(
        "    \"rho_total_solves\": {},\n",
        p3_rows.iter().map(|r| r.rho_solves).sum::<usize>()
    ));
    j.push_str(&format!(
        "    \"rho_total_verified\": {},\n",
        p3_rows.iter().map(|r| r.rho_verified).sum::<usize>()
    ));
    j.push_str(&format!(
        "    \"max_rho_ram_bytes\": {},\n",
        p3_rows.iter().map(|r| r.rho_ram_bytes).max().unwrap_or(0)
    ));
    j.push_str(&format!(
        "    \"ss_ec_loses_to_rho_in_ram_and_ops_16_20b\": {},\n",
        p3_ss_ec_loses_to_rho_16_20
    ));
    j.push_str(&format!("    \"curves_16_20b\": {},\n", p3_curves_16_20));
    j.push_str(&format!(
        "    \"bsgs_gops_ols\": {},\n",
        fmt_ols(&p3_bsgs_gops_ols)
    ));
    j.push_str(&format!(
        "    \"bsgs_ram_ols\": {},\n",
        fmt_ols(&p3_bsgs_ram_ols)
    ));
    j.push_str(&format!(
        "    \"ss_ec_gops_ols\": {},\n",
        fmt_ols(&p3_ss_ec_gops_ols)
    ));
    j.push_str(&format!(
        "    \"ss_ec_ram_ols\": {},\n",
        fmt_ols(&p3_ss_ec_ram_ols)
    ));
    j.push_str(&format!(
        "    \"ss_zmod_ops_ols\": {},\n",
        fmt_ols(&p3_ss_zmod_ops_ols)
    ));
    j.push_str(&format!(
        "    \"ss_zmod_ram_ols\": {},\n",
        fmt_ols(&p3_ss_zmod_ram_ols)
    ));
    j.push_str(&format!(
        "    \"rho_gops_ols\": {},\n",
        fmt_ols(&p3_rho_gops_ols)
    ));
    j.push_str(&format!(
        "    \"rho_ram_ols\": {},\n",
        fmt_ols(&p3_rho_ram_ols)
    ));
    j.push_str(&format!("    \"bits_20_bsgs_mean_gops\": {:.2},\n", p3_20_bsgs_gops));
    j.push_str(&format!("    \"bits_20_bsgs_mean_ram\": {:.2},\n", p3_20_bsgs_ram));
    j.push_str(&format!(
        "    \"bits_20_ss_ec_mean_gops\": {:.2},\n",
        p3_20_ss_ec_gops
    ));
    j.push_str(&format!(
        "    \"bits_20_ss_ec_mean_ram\": {:.2},\n",
        p3_20_ss_ec_ram
    ));
    j.push_str(&format!(
        "    \"bits_20_ss_zmod_mean_ops\": {:.2},\n",
        p3_20_ss_zmod_ops
    ));
    j.push_str(&format!(
        "    \"bits_20_ss_zmod_mean_ram\": {:.2},\n",
        p3_20_ss_zmod_ram
    ));
    j.push_str(&format!("    \"bits_20_rho_mean_gops\": {:.2},\n", p3_20_rho_gops));
    j.push_str(&format!("    \"bits_20_rho_mean_ram\": {:.2}\n", p3_20_rho_ram));
    j.push_str("  },\n");

    // panel3_rows
    j.push_str("  \"panel3_rows\": [\n");
    for (idx, r) in p3_rows.iter().enumerate() {
        let comma = if idx + 1 < p3_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"order\":{},\"targets\":{},\"bsgs_mean_gops\":{:.2},\"bsgs_mean_ops30\":{:.2},\"bsgs_ram_bytes\":{},\"bsgs_mean_ms\":{:.4},\"bsgs_verified\":{},\"ss_ec_mean_gops\":{:.2},\"ss_ec_mean_ops30\":{:.2},\"ss_ec_ram_bytes\":{},\"ss_ec_mean_ms\":{:.4},\"ss_ec_verified\":{},\"ss_zmod_mean_ops\":{:.2},\"ss_zmod_ram_bytes\":{},\"ss_zmod_mean_ms\":{:.4},\"ss_zmod_verified\":{},\"rho_mean_gops\":{:.2},\"rho_mean_ops30\":{:.2},\"rho_ram_bytes\":{},\"rho_mean_ms\":{:.4},\"rho_solves\":{},\"rho_verified\":{}}}{}\n",
            r.bits, r.p, r.order, r.targets_per_curve, r.bsgs_mean_gops, r.bsgs_mean_ops30, r.bsgs_ram_bytes, r.bsgs_mean_ms, r.bsgs_verified,
            r.ss_ec_mean_gops, r.ss_ec_mean_ops30, r.ss_ec_ram_bytes, r.ss_ec_mean_ms, r.ss_ec_verified,
            r.ss_zmod_mean_ops, r.ss_zmod_ram_bytes, r.ss_zmod_mean_ms, r.ss_zmod_verified,
            r.rho_mean_gops, r.rho_mean_ops30, r.rho_ram_bytes, r.rho_mean_ms, r.rho_solves, r.rho_verified, comma
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output parent dir");
    }
    fs::write(&out_path, j).expect("write results json");
    eprintln!(
        "Wave 68C complete in {:.3} s -> {}",
        total_wall_s, out_path
    );
}
