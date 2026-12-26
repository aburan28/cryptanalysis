#![forbid(unsafe_code)]

use prime_rns_crt_ecm::{
    run_panel1, run_panel2, run_panel3, run_panel4, OlsFit, Panel3Config,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6},\"r2\":{:.6}}}",
        o.n, o.slope, o.intercept, o.ci95_low, o.ci95_high, o.r2
    )
}

fn extract_u64(json: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + pat.len()..];
    let colon = rest.find(':').expect("colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("parse u64")
}

fn extract_u64_array(json: &str, key: &str) -> Vec<u64> {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing array {key}"));
    let rest = &json[pos + pat.len()..];
    let lb = rest.find('[').expect("left bracket");
    let rb = rest[lb + 1..].find(']').expect("right bracket");
    let body = &rest[lb + 1..lb + 1 + rb];
    body.split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("u64 elem"))
        .collect()
}

fn extract_u32_triples(json: &str, key: &str) -> Vec<[u32; 3]> {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing triples {key}"));
    let rest = &json[pos + pat.len()..];
    let lb = rest.find('[').expect("outer [");
    let mut depth = 0i32;
    let mut end_idx = lb;
    for (i, ch) in rest[lb..].char_indices() {
        if ch == '[' {
            depth += 1;
        } else if ch == ']' {
            depth -= 1;
            if depth == 0 {
                end_idx = lb + i;
                break;
            }
        }
    }
    let body = &rest[lb + 1..end_idx];
    let mut out = Vec::new();
    let mut i = 0usize;
    let bytes = body.as_bytes();
    while i < bytes.len() {
        if bytes[i] == b'[' {
            let start = i + 1;
            let mut j = start;
            while j < bytes.len() && bytes[j] != b']' {
                j += 1;
            }
            let parts: Vec<u32> = body[start..j]
                .split(',')
                .map(|s| s.trim().parse::<u32>().expect("u32"))
                .collect();
            assert_eq!(parts.len(), 3);
            out.push([parts[0], parts[1], parts[2]]);
            i = j + 1;
        } else {
            i += 1;
        }
    }
    out
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown arg: {other}"),
        }
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let seeds_json = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let s_p1_mod = extract_u64(&seeds_json, "panel1_ecm_moduli");
    let s_p1_cur = extract_u64(&seeds_json, "panel1_ecm_curves");
    let s_p2_cur = extract_u64(&seeds_json, "panel2_ezmz_curves");
    let s_p2_tgt = extract_u64(&seeds_json, "panel2_ezmz_targets");
    let s_p2_wlk = extract_u64(&seeds_json, "panel2_ezmz_walks");
    let s_p3_cur = extract_u64(&seeds_json, "panel3_fp_curves");
    let s_p3_swp = extract_u64(&seeds_json, "panel3_ecm_sweeps");
    let s_p3_prb = extract_u64(&seeds_json, "panel3_aux_probes");
    let s_p4_wlk = extract_u64(&seeds_json, "panel4_rho_walks");

    let p1_bits: Vec<u32> = extract_u64_array(&seeds_json, "panel1_composite_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let b1_min = extract_u64(&seeds_json, "ecm_b1_min");
    let b1_max = extract_u64(&seeds_json, "ecm_b1_max");
    let max_curves = extract_u64(&seeds_json, "ecm_max_curves");

    let p2_triples = extract_u32_triples(&seeds_json, "panel2_prime_bit_triples");

    let p3_bits: Vec<u32> = extract_u64_array(&seeds_json, "panel3_curve_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let ecm_sweep_b1 = extract_u64(&seeds_json, "ecm_sweep_b1");
    let ecm_sweep_curves = extract_u64(&seeds_json, "ecm_sweep_curves_per_prime");
    let aux_primes = extract_u64_array(&seeds_json, "aux_primes");
    let naive_per_pair = extract_u64(&seeds_json, "naive_points_per_pair") as usize;
    let crt_per_pair = extract_u64(&seeds_json, "crt_lift_trials_per_pair") as usize;

    let rns_vec = extract_u64_array(&seeds_json, "rns_basis_primes");
    assert_eq!(rns_vec.len(), 4);
    let rns_primes = [rns_vec[0], rns_vec[1], rns_vec[2], rns_vec[3]];

    let t_all = Instant::now();
    let p1 = run_panel1(&p1_bits, s_p1_mod, s_p1_cur, b1_min, b1_max, max_curves);
    let p2 = run_panel2(&p2_triples, s_p2_cur, s_p2_tgt, s_p2_wlk);
    let (p3, targets_per_curve) = run_panel3(&Panel3Config {
        curve_bits: &p3_bits,
        aux_primes: &aux_primes,
        ecm_sweep_b1,
        ecm_sweep_curves,
        naive_points_per_pair: naive_per_pair,
        crt_lift_trials_per_pair: crt_per_pair,
        seed_curves: s_p3_cur,
        seed_sweeps: s_p3_swp,
        seed_probes: s_p3_prb,
    });
    let p4 = run_panel4(&p3.curves, &targets_per_curve, rns_primes, s_p4_wlk);
    let total_wall_s = t_all.elapsed().as_secs_f64();

    // Serialize deterministic JSON output
    let mut out = String::with_capacity(65536);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-CHINESE-REMAINDER-RNS-ECM-LOCAL-GLOBAL-EC-20261225\",\n");
    out.push_str("  \"expspec_id\": \"EXP-PRNS-001\",\n");
    out.push_str(&format!("  \"total_wall_s\": {total_wall_s:.4},\n"));

    // Panel 1 summary
    out.push_str(&format!(
        "  \"panel1_summary\": {{\"total_composites\":{},\"verified_factorizations\":{},\"ecm_ops_ols\":{},\"ecm_ops30_ols\":{},\"td_ops_ols\":{},\"balanced_ecm_ops_ols\":{},\"balanced_td_ops_ols\":{},\"max_speedup_td_over_ecm_ops\":{:.4},\"mean_44b_td_over_ecm_ops\":{:.4}}},\n",
        p1.rows.len(),
        p1.verified_count,
        fmt_ols(&p1.ecm_ops_ols),
        fmt_ols(&p1.ecm_ops30_ols),
        fmt_ols(&p1.td_ops_ols),
        fmt_ols(&p1.balanced_ecm_ops_ols),
        fmt_ols(&p1.balanced_td_ops_ols),
        p1.max_speedup_td_over_ecm_ops,
        p1.mean_44b_td_over_ecm_ops
    ));

    // Panel 1 rows
    out.push_str("  \"panel1_rows\": [\n");
    for (i, r) in p1.rows.iter().enumerate() {
        let comma = if i + 1 < p1.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"idx\":{},\"bits\":{},\"kind\":\"{}\",\"modulus\":{},\"true_q1\":{},\"true_q2\":{},\"found_q1\":{},\"found_q2\":{},\"verified\":{},\"b1\":{},\"curves_tried\":{},\"ecm_group_ops\":{},\"ecm_fmul\":{},\"ecm_finv\":{},\"ecm_ms\":{:.4},\"td_ops\":{},\"td_ms\":{:.4},\"witness_gcd\":{}}}{comma}\n",
            r.idx, r.bits, r.kind, r.modulus, r.true_q1, r.true_q2, r.found_q1, r.found_q2,
            r.verified, r.b1, r.curves_tried, r.ecm_group_ops, r.ecm_fmul, r.ecm_finv,
            r.ecm_ms, r.td_ops, r.td_ms, r.witness_gcd
        ));
    }
    out.push_str("  ],\n");

    // Panel 2 summary
    out.push_str(&format!(
        "  \"panel2_summary\": {{\"total_curves\":{},\"crt_verified\":{},\"unsplit_verified\":{},\"crt_ops_ols\":{},\"unsplit_ops_ols\":{},\"min_speedup_ops\":{:.4},\"max_speedup_ops\":{:.4},\"top_tier_mean_speedup_ops\":{:.4}}},\n",
        p2.rows.len(),
        p2.crt_verified_count,
        p2.unsplit_verified_count,
        fmt_ols(&p2.crt_ops_ols),
        fmt_ols(&p2.unsplit_ops_ols),
        p2.min_speedup_ops,
        p2.max_speedup_ops,
        p2.top_tier_mean_speedup_ops
    ));

    // Panel 2 rows
    out.push_str("  \"panel2_rows\": [\n");
    for (i, r) in p2.rows.iter().enumerate() {
        let comma = if i + 1 < p2.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"idx\":{},\"prime_bits\":[{},{},{}],\"q_primes\":[{},{},{}],\"n_orders\":[{},{},{}],\"m\":{},\"order_m\":{},\"m_bits\":{:.4},\"crt_verified\":{},\"crt_group_ops\":{},\"crt_ops30\":{},\"crt_ms\":{:.4},\"unsplit_verified\":{},\"unsplit_group_ops\":{},\"unsplit_ops30\":{},\"unsplit_ms\":{:.4},\"speedup_ops\":{:.4}}}{comma}\n",
            r.idx,
            r.prime_bits[0], r.prime_bits[1], r.prime_bits[2],
            r.q_primes[0], r.q_primes[1], r.q_primes[2],
            r.n_orders[0], r.n_orders[1], r.n_orders[2],
            r.m, r.order_m, r.m_bits,
            r.crt_verified, r.crt_group_ops, r.crt_ops30, r.crt_ms,
            r.unsplit_verified, r.unsplit_group_ops, r.unsplit_ops30, r.unsplit_ms,
            r.speedup_ops
        ));
    }
    out.push_str("  ],\n");

    // Panel 3 summary
    out.push_str(&format!(
        "  \"panel3_summary\": {{\"total_curves\":{},\"aux_primes_count\":{},\"total_curve_q_pairs\":{},\"total_ecm_sweep_group_ops\":{},\"total_ecm_sweep_inversions\":{},\"total_nontrivial_gcd_splits\":{},\"total_naive_points\":{},\"total_naive_violations\":{},\"naive_violation_rate\":{:.6},\"theoretical_naive_violation_rate\":{:.6},\"total_crt_lift_dlogs\":{},\"crt_lift_mod_p_preserved\":{},\"crt_lift_mod_q_on_curve\":{},\"auc_half_split\":{:.6},\"auc_parity\":{:.6},\"mi_raw_parity_bits\":{:.6},\"mi_bc_parity_bits\":{:.6},\"mi_raw_mod4_bits\":{:.6},\"mi_bc_mod4_bits\":{:.6},\"crt_probe_recoveries\":{}}},\n",
        p3.rows.len(),
        aux_primes.len(),
        p3.rows.len() * aux_primes.len(),
        p3.total_ecm_sweep_group_ops,
        p3.total_ecm_sweep_inversions,
        p3.total_nontrivial_gcd_splits,
        p3.total_naive_points,
        p3.total_naive_violations,
        p3.naive_violation_rate,
        p3.theoretical_naive_violation_rate,
        p3.total_crt_lift_dlogs,
        p3.crt_lift_mod_p_preserved,
        p3.crt_lift_mod_q_on_curve,
        p3.auc_half_split,
        p3.auc_parity,
        p3.mi_raw_parity_bits,
        p3.mi_bc_parity_bits,
        p3.mi_raw_mod4_bits,
        p3.mi_bc_mod4_bits,
        p3.crt_probe_recoveries
    ));

    // Panel 3 rows
    out.push_str("  \"panel3_rows\": [\n");
    for (i, r) in p3.rows.iter().enumerate() {
        let comma = if i + 1 < p3.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"ecm_sweep_group_ops\":{},\"ecm_sweep_inversions\":{},\"nontrivial_gcd_splits\":{},\"naive_trials\":{},\"naive_violations\":{},\"crt_lift_valid_dlogs\":{},\"crt_probe_recovered\":{},\"crt_probe_aux_used\":{}}}{comma}\n",
            r.idx, r.bits, r.p, r.a, r.b, r.order,
            r.ecm_sweep_group_ops, r.ecm_sweep_inversions, r.nontrivial_gcd_splits,
            r.naive_trials, r.naive_violations, r.crt_lift_valid_dlogs,
            r.crt_probe_recovered, r.crt_probe_aux_used
        ));
    }
    out.push_str("  ],\n");

    // Panel 4 summary
    out.push_str(&format!(
        "  \"panel4_summary\": {{\"total_curves\":{},\"total_solves\":{},\"fp_verified\":{},\"rns_verified\":{},\"exact_group_op_parity_solves\":{},\"global_group_op_ratio\":{:.6},\"global_fmul_overhead_ratio\":{:.4},\"global_ops30_overhead_ratio\":{:.4},\"global_wall_overhead_ratio\":{:.4},\"rns_basis_primes\":[{},{},{},{}],\"fp_ops_ols\":{},\"rns_ops_ols\":{},\"fp_ops30_ols\":{},\"rns_ops30_ols\":{},\"rns_crt_local_lift_recoveries\":{}}},\n",
        p4.rows.len(),
        p4.total_solves,
        p4.fp_verified_count,
        p4.rns_verified_count,
        p4.exact_group_op_parity_solves,
        p4.global_group_op_ratio,
        p4.global_fmul_overhead_ratio,
        p4.global_ops30_overhead_ratio,
        p4.global_wall_overhead_ratio,
        rns_primes[0], rns_primes[1], rns_primes[2], rns_primes[3],
        fmt_ols(&p4.fp_ops_ols),
        fmt_ols(&p4.rns_ops_ols),
        fmt_ols(&p4.fp_ops30_ols),
        fmt_ols(&p4.rns_ops30_ols),
        p3.crt_probe_recoveries
    ));

    // Panel 4 rows
    out.push_str("  \"panel4_rows\": [\n");
    for (i, r) in p4.rows.iter().enumerate() {
        let comma = if i + 1 < p4.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"seeds_verified_fp\":{},\"seeds_verified_rns\":{},\"exact_group_op_parity_count\":{},\"mean_fp_group_ops\":{:.2},\"mean_rns_group_ops\":{:.2},\"mean_fp_fmul\":{:.2},\"mean_rns_fmul\":{:.2},\"fmul_overhead_ratio\":{:.4},\"mean_fp_ops30\":{:.2},\"mean_rns_ops30\":{:.2},\"mean_fp_ms\":{:.4},\"mean_rns_ms\":{:.4},\"wall_overhead_ratio\":{:.4}}}{comma}\n",
            r.idx, r.bits, r.p, r.order, r.seeds_verified_fp, r.seeds_verified_rns,
            r.exact_group_op_parity_count, r.mean_fp_group_ops, r.mean_rns_group_ops,
            r.mean_fp_fmul, r.mean_rns_fmul, r.fmul_overhead_ratio,
            r.mean_fp_ops30, r.mean_rns_ops30, r.mean_fp_ms, r.mean_rns_ms,
            r.wall_overhead_ratio
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    let out_p = Path::new(&out_path);
    if let Some(parent) = out_p.parent() {
        fs::create_dir_all(parent).expect("mkdir parent");
    }
    fs::write(out_p, &out).expect("write results.json");

    eprintln!(
        "Wave 84B done in {:.3}s | P1 ECM {}/{} (slope {:.4} vs TD {:.4}) | P2 E(Z/MZ) {}/{} (CRT slope {:.4} vs unsplit {:.4}, max {:.1}x) | P3 sweeps {} ops {} splits, naive viol {:.2}%, AUC {:.4}, MI_bc {:.6}b, CRT rec {}/28 | P4 RNS {}/{} parity {}/{} fmul {:.2}x wall {:.2}x (slope {:.4})",
        total_wall_s,
        p1.verified_count, p1.rows.len(), p1.ecm_ops_ols.slope, p1.td_ops_ols.slope,
        p2.crt_verified_count, p2.rows.len(), p2.crt_ops_ols.slope, p2.unsplit_ops_ols.slope, p2.max_speedup_ops,
        p3.total_ecm_sweep_group_ops, p3.total_nontrivial_gcd_splits, p3.naive_violation_rate * 100.0,
        p3.auc_half_split, p3.mi_bc_parity_bits, p3.crt_probe_recoveries,
        p4.rns_verified_count, p4.total_solves, p4.exact_group_op_parity_solves, p4.total_solves,
        p4.global_fmul_overhead_ratio, p4.global_wall_overhead_ratio, p4.rns_ops_ols.slope
    );
}
