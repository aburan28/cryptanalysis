#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use prime_ns_pc_sos::panels::{
    run_panel1, run_panel2, run_panel3, run_panel4, serialize_results_json, SeedsConfig,
};

fn parse_u64_field(text: &str, key: &str) -> u64 {
    let pat = format!("\"{}\"", key);
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &text[pos + pat.len()..];
    let colon = rest.find(':').expect("colon after key");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("valid u64")
}

fn parse_u64_array(text: &str, key: &str) -> Vec<u64> {
    let pat = format!("\"{}\"", key);
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing array key {}", key));
    let rest = &text[pos + pat.len()..];
    let lb = rest.find('[').expect("[");
    let rb = rest[lb..].find(']').expect("]");
    let inside = &rest[lb + 1..lb + rb];
    inside
        .split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("valid array u64"))
        .collect()
}

fn parse_seeds(path: &PathBuf) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    let mut p4_fp_fb_by_bit = HashMap::new();
    for bits in [12u32, 14, 16, 18] {
        p4_fp_fb_by_bit.insert(bits, parse_u64_field(&text, &bits.to_string()) as usize);
    }
    SeedsConfig {
        stream_p1a: parse_u64_field(&text, "panel1a_linear"),
        stream_p1c: parse_u64_field(&text, "panel1c_fp3_weil"),
        stream_p2a: parse_u64_field(&text, "panel2a_planted"),
        stream_p2b: parse_u64_field(&text, "panel2b_cold_sos"),
        stream_p3_curves: parse_u64_field(&text, "panel3_cold_curves"),
        stream_p3_targets: parse_u64_field(&text, "panel3_cold_targets"),
        stream_p4_fp_curves: parse_u64_field(&text, "panel4_e2e_fp_curves"),
        stream_p4_fp_targets: parse_u64_field(&text, "panel4_e2e_fp_targets"),
        stream_p4_fp_rho: parse_u64_field(&text, "panel4_e2e_fp_rho"),
        stream_p4_fp3_curves: parse_u64_field(&text, "panel4_e2e_fp3_curves"),
        p1a_primes: parse_u64_array(&text, "panel1a_linear_primes"),
        p1a_dims: parse_u64_array(&text, "panel1a_linear_dims")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p1b_ns: parse_u64_array(&text, "panel1b_php_ns")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p1b_prime: parse_u64_field(&text, "panel1b_php_prime"),
        p1c_primes: parse_u64_array(&text, "panel1c_fp3_primes"),
        p1c_targets_per_prime: parse_u64_field(&text, "panel1c_targets_per_prime") as usize,
        p2_bits: parse_u64_array(&text, "panel2_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        p2_curves_per_bit: parse_u64_field(&text, "panel2_curves_per_bit") as usize,
        p2_sos_iters: parse_u64_field(&text, "panel2_sos_iters") as usize,
        p3_curve_bits: parse_u64_array(&text, "panel3_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        p3_fb_sizes: parse_u64_array(&text, "panel3_fb_sizes")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        p3_nonsplit_probe_targets: parse_u64_field(&text, "panel3_nonsplit_probe_targets") as usize,
        p4_fp_bits: parse_u64_array(&text, "panel4_fp_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        p4_fp_fb_by_bit,
        p4_rho_targets_per_curve: parse_u64_field(&text, "panel4_rho_targets_per_curve") as usize,
        p4_fp3_primes: parse_u64_array(&text, "panel4_fp3_primes"),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1usize;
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
    let seeds_path = seeds_path.expect("missing --seeds <SEEDS.json>");
    let out_path = out_path.expect("missing --out <results.json>");
    let cfg = parse_seeds(&seeds_path);

    let t0 = Instant::now();
    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg);
    let p3 = run_panel3(&cfg);
    let p4 = run_panel4(&cfg);
    let wall_ms = t0.elapsed().as_millis();

    let json = serialize_results_json(&p1, &p2, &p3, &p4, wall_ms);
    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, &json).expect("write results.json");

    println!(
        "Wave 77D complete in {} ms: P1(lin={}, php={}, fp3={}), P2(cold_z={:.3}, max_bw_z={:.3}, exact={}/{}), P3(n={}, dir_dNS_slope={:.4}, dir_dPC_slope={:.4}, sym_dNS_slope={:.4}, sym_dPC_slope={:.4}), P4(rho={:.4}, dir_ic={:.4}, ns_ic={:.4}, fp3_split={:.4})",
        wall_ms,
        p1.linear_rows.len(),
        p1.php_rows.len(),
        p1.fp3_rows.len(),
        p2.cold_global_z,
        p2.cold_max_bitwidth_abs_z,
        p2.cold_exact_recoveries,
        p2.cold_rows.len(),
        p3.rows.len(),
        p3.direct_d_ns_vs_b.slope,
        p3.direct_d_pc_vs_b.slope,
        p3.sym_d_ns_vs_b.slope,
        p3.sym_d_pc_vs_b.slope,
        p4.rho_fmul_slope.slope,
        p4.direct_fmul_slope.slope,
        p4.ns_fp_fmul_slope.slope,
        p4.fp3_single_split_fmul_slope.slope,
    );
}
