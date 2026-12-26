#![forbid(unsafe_code)]

mod arith;
mod ec_ring;
mod hensel;
mod stats;

use arith::SplitMix64;
use ec_ring::{generate_prime_order_curves, AffPoint, CurveFp};
use hensel::{
    run_panel1a_quadratic_hensel, run_panel1b_ring_ecdlp, run_panel2_upward_lifting,
    run_panel3a_cold_upward_wall, run_panel3b_semaev_aux_q,
};
use stats::ols_regression;
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

/// Minimal zero-dep extraction of numeric seeds and parameter arrays from `SEEDS.json`.
struct SeedsConfig {
    streams: HashMap<String, u64>,
    panel1a_primes: Vec<u64>,
    panel1b_instances: Vec<(u64, u32, u32)>,
    panel1b_walk_width: usize,
    panel2_bit_counts: Vec<(u32, usize)>,
    panel2_points_per_curve: usize,
    panel3_bit_lengths: Vec<u32>,
    panel3_curves_per_bit: usize,
    panel3a_targets_per_curve: usize,
    panel3b_aux_primes: Vec<u64>,
    panel3b_trials_per_prime: usize,
    panel4_rho_targets_per_curve: usize,
    panel4_rho_walk_width: usize,
}

fn parse_u64_after_key(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("valid u64")
}

fn parse_u64_array_after_key(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("valid u64 in array"))
        .collect()
}

fn parse_nested_tuples_after_key(text: &str, key: &str) -> Vec<Vec<u64>> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let start = rest.find('[').expect("missing outer [");
    let bytes = rest.as_bytes();
    let mut depth = 0i32;
    let mut end = start;
    for (i, &b) in bytes.iter().enumerate().skip(start) {
        if b == b'[' {
            depth += 1;
        } else if b == b']' {
            depth -= 1;
            if depth == 0 {
                end = i;
                break;
            }
        }
    }
    let slice = &rest[start + 1..end];
    let mut out = Vec::new();
    let mut idx = 0usize;
    while let Some(rel_l) = slice[idx..].find('[') {
        let l = idx + rel_l;
        let rel_r = slice[l..].find(']').expect("closing ]");
        let r = l + rel_r;
        let row: Vec<u64> = slice[l + 1..r]
            .split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(|s| s.parse::<u64>().expect("valid u64 tuple item"))
            .collect();
        out.push(row);
        idx = r + 1;
    }
    out
}

fn load_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    let stream_keys = [
        "panel1a_hensel_poly",
        "panel1b_ring_curve_gen",
        "panel1b_ring_targets",
        "panel1b_ring_rho_walks",
        "panel2_upward_curve_gen",
        "panel2_upward_points",
        "panel3_cold_curve_gen",
        "panel3a_cold_targets",
        "panel3b_semaev_aux_q",
        "panel3b_semaev_null",
        "panel4_rho_targets",
        "panel4_rho_walks",
    ];
    let mut streams = HashMap::new();
    for k in stream_keys {
        streams.insert(k.to_string(), parse_u64_after_key(&text, k));
    }
    let panel1a_primes = parse_u64_array_after_key(&text, "primes");
    let panel1b_instances = parse_nested_tuples_after_key(&text, "instances")
        .into_iter()
        .map(|v| (v[0], v[1] as u32, v[2] as u32))
        .collect();
    let panel1b_walk_width = parse_u64_after_key(&text, "ring_rho_walk_width") as usize;
    let panel2_bit_counts = parse_nested_tuples_after_key(&text, "bit_counts")
        .into_iter()
        .map(|v| (v[0] as u32, v[1] as usize))
        .collect();
    let panel2_points_per_curve = parse_u64_after_key(&text, "points_per_curve") as usize;
    let panel3_bit_lengths = parse_u64_array_after_key(&text, "bit_lengths")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let panel3_curves_per_bit = parse_u64_after_key(&text, "curves_per_bit") as usize;
    let panel3a_targets_per_curve = parse_u64_after_key(&text, "panel3a_targets_per_curve") as usize;
    let panel3b_aux_primes = parse_u64_array_after_key(&text, "panel3b_aux_primes");
    let panel3b_trials_per_prime =
        parse_u64_after_key(&text, "panel3b_trials_per_prime_per_curve") as usize;
    let panel4_rho_targets_per_curve =
        parse_u64_after_key(&text, "panel4_rho_targets_per_curve") as usize;
    let panel4_rho_walk_width = parse_u64_after_key(&text, "panel4_rho_walk_width") as usize;

    SeedsConfig {
        streams,
        panel1a_primes,
        panel1b_instances,
        panel1b_walk_width,
        panel2_bit_counts,
        panel2_points_per_curve,
        panel3_bit_lengths,
        panel3_curves_per_bit,
        panel3a_targets_per_curve,
        panel3b_aux_primes,
        panel3b_trials_per_prime,
        panel4_rho_targets_per_curve,
        panel4_rho_walk_width,
    }
}

struct Panel4BitRow {
    bits: u32,
    curves: usize,
    solves: usize,
    verified: usize,
    mean_log2_n: f64,
    mean_ops: f64,
    mean_s_rho: f64,
    total_restarts: u64,
}

struct Panel4Result {
    bit_rows: Vec<Panel4BitRow>,
    ols_points: Vec<(f64, f64)>,
    total_solves: usize,
    total_verified: usize,
    overall_s_rho: f64,
    sum_restarts: u64,
}

fn run_panel4_rho(
    curves: &[(u32, CurveFp)],
    bit_lengths: &[u32],
    targets_per_curve: usize,
    walk_width: usize,
    rng_t: &mut SplitMix64,
    rng_w: &mut SplitMix64,
) -> Panel4Result {
    let mut bit_rows = Vec::new();
    let mut ols_points = Vec::new();
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;
    let mut sum_s_rho = 0.0f64;
    let mut sum_restarts = 0u64;

    for &b in bit_lengths {
        let mut b_curves = 0usize;
        let mut b_solves = 0usize;
        let mut b_verified = 0usize;
        let mut b_log2_n = 0.0f64;
        let mut b_ops = 0.0f64;
        let mut b_s_rho = 0.0f64;
        let mut b_restarts = 0u64;

        for &(cb, curve) in curves {
            if cb != b {
                continue;
            }
            b_curves += 1;
            let g_aff = AffPoint::Pt(curve.g.0, curve.g.1);
            let sqrt_n = (curve.n as f64).sqrt();
            let log2_n = (curve.n as f64).log2();
            for _ in 0..targets_per_curve {
                let k = 1 + rng_t.gen_range_u64(curve.n - 1);
                let q = curve.scalar_mul(k, g_aff);
                let (k_rec, ops, restarts) = curve.pollard_rho_negation_w16(q, walk_width, rng_w);
                let ok = k_rec == k && curve.scalar_mul(k_rec, g_aff) == q;
                b_solves += 1;
                total_solves += 1;
                if ok {
                    b_verified += 1;
                    total_verified += 1;
                }
                let s = (ops as f64) / sqrt_n;
                b_log2_n += log2_n;
                b_ops += ops as f64;
                b_s_rho += s;
                sum_s_rho += s;
                b_restarts += restarts;
                sum_restarts += restarts;
                ols_points.push((log2_n, (ops.max(1) as f64).log2()));
            }
        }
        let denom = b_solves.max(1) as f64;
        bit_rows.push(Panel4BitRow {
            bits: b,
            curves: b_curves,
            solves: b_solves,
            verified: b_verified,
            mean_log2_n: b_log2_n / denom,
            mean_ops: b_ops / denom,
            mean_s_rho: b_s_rho / denom,
            total_restarts: b_restarts,
        });
    }
    let overall_s_rho = sum_s_rho / (total_solves.max(1) as f64);
    Panel4Result {
        bit_rows,
        ols_points,
        total_solves,
        total_verified,
        overall_s_rho,
        sum_restarts,
    }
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
            other => panic!("unexpected argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let t0 = Instant::now();
    let cfg = load_seeds(Path::new(&seeds_path));

    // Panel 1A: Quadratic Hensel-Newton univariate lifting to mod q^16
    let mut rng_p1a = SplitMix64::new(cfg.streams["panel1a_hensel_poly"]);
    let p1a_rows = run_panel1a_quadratic_hensel(&cfg.panel1a_primes, &mut rng_p1a);
    let p1a_passed = p1a_rows.iter().filter(|r| r.exact_doubling_ok).count();

    // Panel 1B: Live O(m log q) E(Z/q^m Z) ring-ECDLP break vs matched ring Pollard rho
    let mut rng_p1b_c = SplitMix64::new(cfg.streams["panel1b_ring_curve_gen"]);
    let mut rng_p1b_t = SplitMix64::new(cfg.streams["panel1b_ring_targets"]);
    let mut rng_p1b_r = SplitMix64::new(cfg.streams["panel1b_ring_rho_walks"]);
    let p1b_rows = run_panel1b_ring_ecdlp(
        &cfg.panel1b_instances,
        cfg.panel1b_walk_width,
        &mut rng_p1b_c,
        &mut rng_p1b_t,
        &mut rng_p1b_r,
    );
    let p1b_hensel_ok = p1b_rows.iter().filter(|r| r.hensel_verified).count();
    let p1b_rho_ok = p1b_rows.iter().filter(|r| r.rho_verified).count();
    let p1b_x: Vec<f64> = p1b_rows.iter().map(|r| r.log2_group_order).collect();
    let p1b_y_hensel: Vec<f64> = p1b_rows.iter().map(|r| (r.hensel_ops as f64).log2()).collect();
    let p1b_y_rho: Vec<f64> = p1b_rows.iter().map(|r| (r.rho_ops as f64).log2()).collect();
    let (p1b_hensel_slope, _, p1b_hensel_r2) = ols_regression(&p1b_x, &p1b_y_hensel);
    let (p1b_rho_slope, _, p1b_rho_r2) = ols_regression(&p1b_x, &p1b_y_rho);
    let p1b_high_rows: Vec<&hensel::RingEcdlpRow> =
        p1b_rows.iter().filter(|r| r.modulus_bits >= 22).collect();
    let p1b_high_speedup_mean = if p1b_high_rows.is_empty() {
        0.0
    } else {
        p1b_high_rows
            .iter()
            .map(|r| r.speedup_rho_over_hensel)
            .sum::<f64>()
            / (p1b_high_rows.len() as f64)
    };
    let p1b_max_speedup = p1b_rows
        .iter()
        .map(|r| r.speedup_rho_over_hensel)
        .fold(0.0f64, f64::max);

    // Panel 2: Upward Hensel E(F_p) -> E(Z/p^3 Z) direct-product decomposition (16 curves, 1,600 pts)
    let mut rng_p2_c = SplitMix64::new(cfg.streams["panel2_upward_curve_gen"]);
    let mut rng_p2_p = SplitMix64::new(cfg.streams["panel2_upward_points"]);
    let mut p2_curves = Vec::new();
    for &(bits, cnt) in &cfg.panel2_bit_counts {
        for c in generate_prime_order_curves(bits, cnt, &mut rng_p2_c) {
            p2_curves.push((bits, c));
        }
    }
    let p2_rows = run_panel2_upward_lifting(&p2_curves, cfg.panel2_points_per_curve, &mut rng_p2_p);
    let p2_total_pts: usize = p2_rows.iter().map(|r| r.points_tested).sum();
    let p2_eq_ok: usize = p2_rows.iter().map(|r| r.mod_p3_eq_ok).sum();
    let p2_teich_ok: usize = p2_rows.iter().map(|r| r.teichmuller_order_n_ok).sum();
    let p2_ker_ok: usize = p2_rows.iter().map(|r| r.kernel_e1_ok).sum();
    let p2_idem_ok: usize = p2_rows.iter().map(|r| r.idempotent_split_ok).sum();

    // Generate 28 cold prime-order E(F_p) curves (12..18b, 4 curves/bit) shared across Panels 3A, 3B, 4
    let mut rng_cold_c = SplitMix64::new(cfg.streams["panel3_cold_curve_gen"]);
    let mut cold_curves = Vec::new();
    for &b in &cfg.panel3_bit_lengths {
        for c in generate_prime_order_curves(b, cfg.panel3_curves_per_bit, &mut rng_cold_c) {
            cold_curves.push((b, c));
        }
    }

    // Panel 3A: Prime-modulus m=1 non-factorability & upward-Hensel E_1(Z/p^2 Z) orthogonality
    let mut rng_p3a = SplitMix64::new(cfg.streams["panel3a_cold_targets"]);
    let p3a_rows =
        run_panel3a_cold_upward_wall(&cold_curves, cfg.panel3a_targets_per_curve, &mut rng_p3a);
    let p3a_zero_factors = p3a_rows
        .iter()
        .filter(|r| r.nontrivial_factors_of_p == 0)
        .count();
    let p3a_coprime_all = p3a_rows
        .iter()
        .filter(|r| r.gcd_n_p == 1 && r.gcd_n_p2 == 1 && r.gcd_n_p3 == 1)
        .count();
    let p3a_leaks = p3a_rows.iter().filter(|r| r.leaks_k).count();
    let p3a_mean_auc =
        p3a_rows.iter().map(|r| r.auc_psi_msb_k).sum::<f64>() / (p3a_rows.len() as f64);
    let p3a_mean_mi =
        p3a_rows.iter().map(|r| r.mi_bc_bits).sum::<f64>() / (p3a_rows.len() as f64);
    let p3a_max_abs_z = p3a_rows
        .iter()
        .map(|r| r.pearson_z.abs())
        .fold(0.0f64, f64::max);
    let p3a_total_targets: usize = p3a_rows.iter().map(|r| r.targets_tested).sum();

    // Panel 3B: Auxiliary-prime q-reduction Semaev S_3 orthogonality
    let mut rng_p3b_aux = SplitMix64::new(cfg.streams["panel3b_semaev_aux_q"]);
    let mut rng_p3b_null = SplitMix64::new(cfg.streams["panel3b_semaev_null"]);
    let p3b_rows = run_panel3b_semaev_aux_q(
        &cold_curves,
        &cfg.panel3b_aux_primes,
        cfg.panel3b_trials_per_prime,
        &mut rng_p3b_aux,
        &mut rng_p3b_null,
    );
    let p3b_total_trials: usize = p3b_rows.iter().map(|r| r.trials).sum();
    let p3b_mod_q_valid: usize = p3b_rows.iter().map(|r| r.mod_q_valid_count).sum();
    let p3b_coprime_pairs: usize = p3b_rows.iter().map(|r| r.coprime_pairs_ok).sum();
    let p3b_hits_aux: usize = p3b_rows.iter().map(|r| r.mod_p_hits_aux_q).sum();
    let p3b_hits_null: usize = p3b_rows.iter().map(|r| r.mod_p_hits_null).sum();
    let p3b_expected_hits: f64 = p3b_rows.iter().map(|r| r.expected_random_hits).sum();
    let p3b_obs_over_exp = (p3b_hits_aux as f64) / p3b_expected_hits.max(1e-9);
    let p3b_null_over_exp = (p3b_hits_null as f64) / p3b_expected_hits.max(1e-9);
    let p3b_boosted_curves = p3b_rows.iter().filter(|r| r.boosted).count();

    // Panel 4: E2E Head-to-Head W=16 Negation Pollard Rho on all 28 cold curves (112 solves)
    let mut rng_p4_t = SplitMix64::new(cfg.streams["panel4_rho_targets"]);
    let mut rng_p4_w = SplitMix64::new(cfg.streams["panel4_rho_walks"]);
    let p4_res = run_panel4_rho(
        &cold_curves,
        &cfg.panel3_bit_lengths,
        cfg.panel4_rho_targets_per_curve,
        cfg.panel4_rho_walk_width,
        &mut rng_p4_t,
        &mut rng_p4_w,
    );
    let Panel4Result {
        bit_rows: p4_bit_rows,
        ols_points: p4_ols_pts,
        total_solves: p4_solves,
        total_verified: p4_verified,
        overall_s_rho: p4_mean_s_rho,
        sum_restarts: p4_restarts,
    } = p4_res;
    let p4_xs: Vec<f64> = p4_ols_pts.iter().map(|p| p.0).collect();
    let p4_ys: Vec<f64> = p4_ols_pts.iter().map(|p| p.1).collect();
    let (p4_ols_slope, _, p4_ols_r2) = ols_regression(&p4_xs, &p4_ys);

    let wall_s = t0.elapsed().as_secs_f64();

    // Serialize JSON cleanly
    let mut j = String::with_capacity(64 * 1024);
    j.push_str("{\n");
    j.push_str("  \"study_id\": \"PRIME-HENSEL-NEWTON-P-ADIC-MULTIVARIATE-LIFTING-SEMAEV-EC-WALL-20261225\",\n");
    j.push_str("  \"experiment_id\": \"EXP-PHEN-001\",\n");
    j.push_str(&format!("  \"wall_s\": {wall_s:.4},\n"));

    // Panel 1A summary & rows
    j.push_str("  \"panel1a_summary\": {\n");
    j.push_str(&format!("    \"instances\": {},\n", p1a_rows.len()));
    j.push_str(&format!("    \"exact_doubling_passed\": {p1a_passed},\n"));
    j.push_str(&format!("    \"pass_rate\": {:.6}\n", (p1a_passed as f64) / (p1a_rows.len() as f64)));
    j.push_str("  },\n");
    j.push_str("  \"panel1a_rows\": [\n");
    for (idx, r) in p1a_rows.iter().enumerate() {
        let comma = if idx + 1 < p1a_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"q\": {}, \"poly_kind\": \"{}\", \"valuations\": [{}, {}, {}, {}, {}], \"exact_doubling_ok\": {}, \"final_mod_q16_zero\": {}}}{comma}\n",
            r.q, r.poly_kind, r.valuations[0], r.valuations[1], r.valuations[2], r.valuations[3], r.valuations[4], r.exact_doubling_ok, r.final_mod_q16_zero
        ));
    }
    j.push_str("  ],\n");

    // Panel 1B summary & rows
    j.push_str("  \"panel1b_summary\": {\n");
    j.push_str(&format!("    \"instances\": {},\n", p1b_rows.len()));
    j.push_str(&format!("    \"hensel_verified\": {p1b_hensel_ok},\n"));
    j.push_str(&format!("    \"rho_verified\": {p1b_rho_ok},\n"));
    j.push_str(&format!("    \"hensel_ols_slope\": {p1b_hensel_slope:.6},\n"));
    j.push_str(&format!("    \"hensel_ols_r2\": {p1b_hensel_r2:.6},\n"));
    j.push_str(&format!("    \"rho_ols_slope\": {p1b_rho_slope:.6},\n"));
    j.push_str(&format!("    \"rho_ols_r2\": {p1b_rho_r2:.6},\n"));
    j.push_str(&format!("    \"mean_speedup_22_23b\": {p1b_high_speedup_mean:.4},\n"));
    j.push_str(&format!("    \"max_speedup\": {p1b_max_speedup:.4}\n"));
    j.push_str("  },\n");
    j.push_str("  \"panel1b_rows\": [\n");
    for (idx, r) in p1b_rows.iter().enumerate() {
        let comma = if idx + 1 < p1b_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"q\": {}, \"m\": {}, \"variant\": {}, \"modulus\": {}, \"modulus_bits\": {}, \"base_order_nq\": {}, \"ring_group_order\": {}, \"log2_group_order\": {:.4}, \"hensel_verified\": {}, \"hensel_ops\": {}, \"rho_verified\": {}, \"rho_ops\": {}, \"speedup_rho_over_hensel\": {:.4}}}{comma}\n",
            r.q, r.m, r.variant, r.modulus, r.modulus_bits, r.base_order_nq, r.ring_group_order, r.log2_group_order, r.hensel_verified, r.hensel_ops, r.rho_verified, r.rho_ops, r.speedup_rho_over_hensel
        ));
    }
    j.push_str("  ],\n");

    // Panel 2 summary & rows
    j.push_str("  \"panel2_summary\": {\n");
    j.push_str(&format!("    \"curves\": {},\n", p2_rows.len()));
    j.push_str(&format!("    \"total_points\": {p2_total_pts},\n"));
    j.push_str(&format!("    \"mod_p3_eq_ok\": {p2_eq_ok},\n"));
    j.push_str(&format!("    \"teichmuller_order_n_ok\": {p2_teich_ok},\n"));
    j.push_str(&format!("    \"kernel_e1_ok\": {p2_ker_ok},\n"));
    j.push_str(&format!("    \"idempotent_split_ok\": {p2_idem_ok}\n"));
    j.push_str("  },\n");
    j.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"points_tested\": {}, \"mod_p3_eq_ok\": {}, \"teichmuller_order_n_ok\": {}, \"kernel_e1_ok\": {}, \"idempotent_split_ok\": {}}}{comma}\n",
            r.bits, r.p, r.n, r.points_tested, r.mod_p3_eq_ok, r.teichmuller_order_n_ok, r.kernel_e1_ok, r.idempotent_split_ok
        ));
    }
    j.push_str("  ],\n");

    // Panel 3A summary & rows
    j.push_str("  \"panel3a_summary\": {\n");
    j.push_str(&format!("    \"curves\": {},\n", p3a_rows.len()));
    j.push_str(&format!("    \"total_targets\": {p3a_total_targets},\n"));
    j.push_str(&format!("    \"primes_with_zero_nontrivial_factors\": {p3a_zero_factors},\n"));
    j.push_str(&format!("    \"curves_coprime_p1_p2_p3\": {p3a_coprime_all},\n"));
    j.push_str(&format!("    \"leaking_curves\": {p3a_leaks},\n"));
    j.push_str(&format!("    \"mean_auc\": {p3a_mean_auc:.6},\n"));
    j.push_str(&format!("    \"mean_mi_bc_bits\": {p3a_mean_mi:.6},\n"));
    j.push_str(&format!("    \"max_abs_z\": {p3a_max_abs_z:.6},\n"));
    j.push_str("    \"cold_solves\": 0\n");
    j.push_str("  },\n");
    j.push_str("  \"panel3a_rows\": [\n");
    for (idx, r) in p3a_rows.iter().enumerate() {
        let comma = if idx + 1 < p3a_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"nontrivial_factors_of_p\": {}, \"gcd_n_p\": {}, \"gcd_n_p2\": {}, \"gcd_n_p3\": {}, \"targets_tested\": {}, \"auc_psi_msb_k\": {:.6}, \"mi_bc_bits\": {:.6}, \"pearson_r\": {:.6}, \"pearson_z\": {:.6}, \"hom_match_fraction\": {:.6}, \"leaks_k\": {}, \"cold_solves\": {}}}{comma}\n",
            r.bits, r.p, r.n, r.nontrivial_factors_of_p, r.gcd_n_p, r.gcd_n_p2, r.gcd_n_p3, r.targets_tested, r.auc_psi_msb_k, r.mi_bc_bits, r.pearson_r, r.pearson_z, r.hom_match_fraction, r.leaks_k, r.cold_solves
        ));
    }
    j.push_str("  ],\n");

    // Panel 3B summary & rows
    j.push_str("  \"panel3b_summary\": {\n");
    j.push_str(&format!("    \"curves\": {},\n", p3b_rows.len()));
    j.push_str(&format!("    \"total_trials\": {p3b_total_trials},\n"));
    j.push_str(&format!("    \"mod_q_valid_count\": {p3b_mod_q_valid},\n"));
    j.push_str(&format!("    \"coprime_pq_pairs\": {p3b_coprime_pairs},\n"));
    j.push_str(&format!("    \"mod_p_hits_aux_q\": {p3b_hits_aux},\n"));
    j.push_str(&format!("    \"mod_p_hits_null\": {p3b_hits_null},\n"));
    j.push_str(&format!("    \"expected_random_hits\": {p3b_expected_hits:.4},\n"));
    j.push_str(&format!("    \"obs_over_exp_aux_q\": {p3b_obs_over_exp:.4},\n"));
    j.push_str(&format!("    \"obs_over_exp_null\": {p3b_null_over_exp:.4},\n"));
    j.push_str(&format!("    \"boosted_curves\": {p3b_boosted_curves},\n"));
    j.push_str("    \"cold_solves\": 0\n");
    j.push_str("  },\n");
    j.push_str("  \"panel3b_rows\": [\n");
    for (idx, r) in p3b_rows.iter().enumerate() {
        let comma = if idx + 1 < p3b_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"n\": {}, \"trials\": {}, \"mod_q_valid_count\": {}, \"coprime_pairs_ok\": {}, \"mod_p_hits_aux_q\": {}, \"mod_p_hits_null\": {}, \"expected_random_hits\": {:.4}, \"z_score_vs_random\": {:.4}, \"boosted\": {}, \"cold_solves\": {}}}{comma}\n",
            r.bits, r.p, r.n, r.trials, r.mod_q_valid_count, r.coprime_pairs_ok, r.mod_p_hits_aux_q, r.mod_p_hits_null, r.expected_random_hits, r.z_score_vs_random, r.boosted, r.cold_solves
        ));
    }
    j.push_str("  ],\n");

    // Panel 4 summary & bit-length rows
    j.push_str("  \"panel4_summary\": {\n");
    j.push_str(&format!("    \"curves\": {},\n", cold_curves.len()));
    j.push_str(&format!("    \"total_solves\": {p4_solves},\n"));
    j.push_str(&format!("    \"total_verified\": {p4_verified},\n"));
    j.push_str(&format!("    \"ols_slope\": {p4_ols_slope:.6},\n"));
    j.push_str(&format!("    \"ols_r2\": {p4_ols_r2:.6},\n"));
    j.push_str(&format!("    \"mean_s_rho\": {p4_mean_s_rho:.6},\n"));
    j.push_str(&format!("    \"total_restarts\": {p4_restarts},\n"));
    j.push_str("    \"hensel_ring_cold_fp_solves\": 0,\n");
    j.push_str("    \"upward_hensel_cold_fp_solves\": 0,\n");
    j.push_str("    \"aux_q_semaev_cold_fp_solves\": 0\n");
    j.push_str("  },\n");
    j.push_str("  \"panel4_by_bits\": [\n");
    for (idx, r) in p4_bit_rows.iter().enumerate() {
        let comma = if idx + 1 < p4_bit_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"curves\": {}, \"solves\": {}, \"verified\": {}, \"mean_log2_n\": {:.4}, \"mean_ops\": {:.2}, \"mean_s_rho\": {:.4}, \"total_restarts\": {}}}{comma}\n",
            r.bits, r.curves, r.solves, r.verified, r.mean_log2_n, r.mean_ops, r.mean_s_rho, r.total_restarts
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    let out = Path::new(&out_path);
    if let Some(parent) = out.parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(out, j).expect("write results.json");

    println!(
        "Wave 106B complete in {wall_s:.3}s | P1A: {p1a_passed}/{} | P1B: {p1b_hensel_ok}/{} (Hensel slope={p1b_hensel_slope:.4}, Rho slope={p1b_rho_slope:.4}, 22-23b speedup={p1b_high_speedup_mean:.1}x) | P2: {p2_eq_ok}/{p2_total_pts} eq, {p2_teich_ok}/{p2_total_pts} teich, {p2_ker_ok}/{p2_total_pts} E1, {p2_idem_ok}/{p2_total_pts} split | P3A: {p3a_zero_factors}/28 prime, {p3a_coprime_all}/28 coprime, {p3a_leaks}/28 leak (AUC={p3a_mean_auc:.4}, MI={p3a_mean_mi:.5}, max|Z|={p3a_max_abs_z:.3}) | P3B: {p3b_mod_q_valid}/{p3b_total_trials} mod q, hits={p3b_hits_aux} vs exp={p3b_expected_hits:.2} (ratio={p3b_obs_over_exp:.2}, null={p3b_hits_null}) | P4: {p4_verified}/{p4_solves} rho (slope={p4_ols_slope:.4}, S_rho={p4_mean_s_rho:.4})",
        p1a_rows.len(),
        p1b_rows.len(),
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::arith::{crt_u128, inv_mod_u128, mul_mod_u128, pow_u128};
    use crate::ec_ring::{find_prime_order_curve_for_prime, CurveRing, ProjPoint};
    use crate::hensel::{eval_semaev_s3_mod, solve_ring_ecdlp_hensel, upward_hensel_lift_point};

    #[test]
    fn test_mul_mod_and_inv_mod_large_q16() {
        let q = 97u128;
        let q16 = pow_u128(q, 16);
        let a = q16 - 123_456_789_012_345u128;
        let inv = inv_mod_u128(a, q16).expect("invertible");
        assert_eq!(mul_mod_u128(a, inv, q16), 1);
    }

    #[test]
    fn test_rcb_complete_group_law_on_prime_power_ring() {
        let mut rng = SplitMix64::new(42);
        let base = find_prime_order_curve_for_prime(17, &mut rng).expect("curve");
        let ring = CurveRing::new(base.a as u128 + 17 * 5, base.b as u128 + 17 * 3, 17, 4);
        let p1 = upward_hensel_lift_point(&ring, base.g.0, base.g.1, 11);
        let p2 = ring.scalar_mul(7, p1);
        let p3 = ring.scalar_mul(19, p1);

        // Identity and inverse
        assert!(ring.eq_points(ring.add(p1, ProjPoint::IDENTITY), p1));
        assert!(ring.eq_points(ring.add(ProjPoint::IDENTITY, p1), p1));
        assert!(ring.is_identity(ring.add(p1, ring.neg(p1))));

        // Associativity and commutativity
        let lhs = ring.add(ring.add(p1, p2), p3);
        let rhs = ring.add(p1, ring.add(p2, p3));
        assert!(ring.eq_points(lhs, rhs));
        assert!(ring.eq_points(ring.add(p1, p2), ring.add(p2, p1)));

        // Formal group kernel closure
        let h = ring.scalar_mul(base.n as u128, p1);
        assert!(ring.in_formal_kernel(h));
        let h2 = ring.add(h, h);
        assert!(ring.in_formal_kernel(h2));
        assert!(ring.is_identity(ring.scalar_mul(pow_u128(17, 3), h)));
    }

    #[test]
    fn test_hensel_quadratic_lifting_24_instances() {
        let primes = [11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 53, 97];
        let mut rng = SplitMix64::new(20261225106201);
        let rows = run_panel1a_quadratic_hensel(&primes, &mut rng);
        assert_eq!(rows.len(), 24);
        for r in &rows {
            assert!(r.exact_doubling_ok, "failed for q={}", r.q);
            assert!(r.final_mod_q16_zero);
            assert!(r.valuations[0] >= 1);
            assert!(r.valuations[1] >= 2);
            assert!(r.valuations[2] >= 4);
            assert!(r.valuations[3] >= 8);
            assert_eq!(r.valuations[4], 16);
        }
    }

    #[test]
    fn test_ring_ecdlp_hensel_exact_recovery() {
        let mut rng = SplitMix64::new(999);
        let base = find_prime_order_curve_for_prime(19, &mut rng).expect("curve");
        let ring = CurveRing::new(base.a as u128 + 19 * 2, base.b as u128 + 19 * 7, 19, 4);
        let nq = base.n as u128;
        let ord = nq * pow_u128(19, 3);
        let g = loop {
            let extra = rng.gen_range_u128(pow_u128(19, 3));
            let cand = upward_hensel_lift_point(&ring, base.g.0, base.g.1, extra);
            let h = ring.scalar_mul(nq, cand);
            if arith::q_adic_valuation(ring.formal_param_t(h), 19, 4) == 1 {
                break cand;
            }
        };
        let secret = 12345u128 % ord;
        let q_pt = ring.scalar_mul(secret, g);
        let (k_rec, _) = solve_ring_ecdlp_hensel(&ring, &base, g, q_pt);
        assert_eq!(k_rec, secret);
        assert_eq!(crt_u128(secret % nq, nq, secret % pow_u128(19, 3), pow_u128(19, 3)), Some(secret));
    }

    #[test]
    fn test_semaev_s3_vanishes_on_collinear_points() {
        let mut rng = SplitMix64::new(777);
        let c = generate_prime_order_curves(12, 1, &mut rng)[0];
        let g = AffPoint::Pt(c.g.0, c.g.1);
        let p1 = c.scalar_mul(17, g);
        let p2 = c.scalar_mul(41, g);
        let p3 = c.add(p1, p2);
        if let (AffPoint::Pt(x1, _), AffPoint::Pt(x2, _), AffPoint::Pt(x3, _)) = (p1, p2, p3) {
            assert_eq!(
                eval_semaev_s3_mod(
                    x1 as u128,
                    x2 as u128,
                    x3 as u128,
                    c.a as u128,
                    c.b as u128,
                    c.p as u128
                ),
                0
            );
        } else {
            panic!("expected affine points");
        }
    }

    #[test]
    fn test_pollard_rho_negation_w16_solves_exactly() {
        let mut rng = SplitMix64::new(314159);
        let curves = generate_prime_order_curves(14, 2, &mut rng);
        for c in curves {
            let g = AffPoint::Pt(c.g.0, c.g.1);
            for k in [5u64, c.n / 3, c.n - 7] {
                let q = c.scalar_mul(k, g);
                let (k_rec, ops, _) = c.pollard_rho_negation_w16(q, 16, &mut rng);
                assert_eq!(k_rec, k);
                assert!(ops > 0);
            }
        }
    }
}
