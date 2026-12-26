#![forbid(unsafe_code)]

use prime_legendre_prf_lc::*;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("invalid u64")
}

fn parse_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array {key} in SEEDS.json"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("invalid u32"))
            }
        })
        .collect()
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6},\"n\":{}}}",
        o.slope, o.intercept, o.r2, o.ci95_lo, o.ci95_hi, o.n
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
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let t_total = Instant::now();
    let seeds_txt = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");

    let p1_bits = parse_u32_array(&seeds_txt, "panel1_prime_bits");
    let p1_equiv = parse_u64_field(&seeds_txt, "equivariance_triples_per_prime") as usize;
    let p1_win = parse_u64_field(&seeds_txt, "window_len") as usize;
    let p1_ver = parse_u64_field(&seeds_txt, "verify_queries") as usize;
    let p1_trials = parse_u64_field(&seeds_txt, "tmd_online_trials_per_prime") as usize;

    let p2_degs: Vec<usize> = parse_u32_array(&seeds_txt, "lfsr_degrees")
        .into_iter()
        .map(|d| d as usize)
        .collect();
    let p2_lfsr_len = parse_u64_field(&seeds_txt, "lfsr_seq_len") as usize;
    let p2_ec_bits = parse_u32_array(&seeds_txt, "ec_curve_bits");
    let p2_min_ord = parse_u64_field(&seeds_txt, "ec_min_order");
    let p2_max_ord = parse_u64_field(&seeds_txt, "ec_max_order");

    let p3_bits = parse_u32_array(&seeds_txt, "panel3_cold_curve_bits");
    let p3_pairs = parse_u64_field(&seeds_txt, "equivariance_pairs_per_curve") as usize;
    let p3_neg1 = parse_u64_field(&seeds_txt, "neg1_checks_per_p3mod4_curve") as usize;
    let p3_wt = parse_u64_field(&seeds_txt, "window_targets_per_curve") as usize;

    let p4_w = parse_u64_field(&seeds_txt, "rho_walk_width") as usize;
    let p4_seeds = parse_u64_field(&seeds_txt, "rho_seeds_per_curve") as usize;
    let p4_bsgs_l = parse_u64_field(&seeds_txt, "ec_bsgs_window_len") as usize;
    let p4_probe_l = parse_u64_field(&seeds_txt, "equivariance_probe_window_len") as usize;

    let s_p1_p = parse_u64_field(&seeds_txt, "panel1_prime_gen");
    let s_p1_e = parse_u64_field(&seeds_txt, "panel1_equivariance");
    let s_p1_k = parse_u64_field(&seeds_txt, "panel1_attack_keys");
    let s_p2_l = parse_u64_field(&seeds_txt, "panel2_lfsr_gen");
    let s_p2_e = parse_u64_field(&seeds_txt, "panel2_ec_curve_gen");
    let s_p3_c = parse_u64_field(&seeds_txt, "panel3_cold_curve_gen");
    let s_p3_e = parse_u64_field(&seeds_txt, "panel3_equivariance_audit");
    let s_p3_w = parse_u64_field(&seeds_txt, "panel3_window_audit");
    let s_p4_t = parse_u64_field(&seeds_txt, "panel4_e2e_targets");
    let s_p4_w = parse_u64_field(&seeds_txt, "panel4_rho_walks");

    let t1 = Instant::now();
    let p1 = run_panel1(
        &p1_bits,
        Panel1Config {
            equiv_per_prime: p1_equiv,
            win_len: p1_win,
            verify_queries: p1_ver,
            tmd_trials: p1_trials,
            seed_primes: s_p1_p,
            seed_equiv: s_p1_e,
            seed_keys: s_p1_k,
        },
    );
    let p1_wall_s = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let p2 = run_panel2(
        &p2_degs,
        p2_lfsr_len,
        &p2_ec_bits,
        p2_min_ord,
        p2_max_ord,
        s_p2_l,
        s_p2_e,
    );
    let p2_wall_s = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    let cold_curves = generate_cold_curves(&p3_bits, s_p3_c);
    let p3 = run_panel3(&cold_curves, p3_pairs, p3_neg1, p3_wt, p1_win, s_p3_e, s_p3_w);
    let p3_wall_s = t3.elapsed().as_secs_f64();

    let t4 = Instant::now();
    let p4 = run_panel4(
        &cold_curves,
        p4_w,
        p4_seeds,
        p4_bsgs_l,
        p4_probe_l,
        s_p4_t,
        s_p4_w,
    );
    let p4_wall_s = t4.elapsed().as_secs_f64();
    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Emit structured JSON
    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-LEGENDRE-PRF-LINEAR-COMPLEXITY-VS-EC-20261225\",\n");
    json.push_str("  \"expspec_id\": \"EXP-PQRP-001\",\n");
    json.push_str(&format!(
        "  \"timing_s\": {{\"panel1\":{p1_wall_s:.4},\"panel2\":{p2_wall_s:.4},\"panel3\":{p3_wall_s:.4},\"panel4\":{p4_wall_s:.4},\"total\":{total_wall_s:.4}}},\n"
    ));

    // Panel 1
    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!("    \"total_primes\": {},\n", p1.total_primes));
    json.push_str(&format!(
        "    \"total_equivariance_checked\": {},\n",
        p1.total_equivariance_checked
    ));
    json.push_str(&format!(
        "    \"total_equivariance_passed\": {},\n",
        p1.total_equivariance_passed
    ));
    json.push_str(&format!(
        "    \"total_square_invariance_passed\": {},\n",
        p1.total_square_invariance_passed
    ));
    json.push_str(&format!("    \"tmd_recovered\": {},\n", p1.tmd_recovered));
    json.push_str(&format!(
        "    \"tmd_trials_total\": {},\n",
        p1.tmd_trials_total
    ));
    json.push_str(&format!(
        "    \"tmd_trials_recovered\": {},\n",
        p1.tmd_trials_recovered
    ));
    json.push_str(&format!("    \"khov_recovered\": {},\n", p1.khov_recovered));
    json.push_str(&format!("    \"naive_recovered\": {},\n", p1.naive_recovered));
    json.push_str(&format!(
        "    \"tmd_online_probes_ols\": {},\n",
        fmt_ols(&p1.tmd_online_probes_ols)
    ));
    json.push_str(&format!(
        "    \"tmd_online_ops_ols\": {},\n",
        fmt_ols(&p1.tmd_online_ops_ols)
    ));
    json.push_str(&format!(
        "    \"khov_queries_ols\": {},\n",
        fmt_ols(&p1.khov_queries_ols)
    ));
    json.push_str(&format!(
        "    \"khov_total_ops_ols\": {},\n",
        fmt_ols(&p1.khov_total_ops_ols)
    ));
    json.push_str(&format!(
        "    \"naive_ops_ols\": {},\n",
        fmt_ols(&p1.naive_ops_ols)
    ));
    json.push_str(&format!(
        "    \"min_speedup_tmd_vs_naive\": {:.4},\n",
        p1.min_speedup_tmd_vs_naive
    ));
    json.push_str(&format!(
        "    \"max_speedup_tmd_vs_naive\": {:.4},\n",
        p1.max_speedup_tmd_vs_naive
    ));
    json.push_str(&format!(
        "    \"bits_20_mean_speedup_tmd_vs_naive\": {:.4},\n",
        p1.bits_20_mean_speedup_tmd_vs_naive
    ));
    json.push_str(&format!(
        "    \"bits_20_mean_speedup_khov_vs_naive\": {:.4}\n",
        p1.bits_20_mean_speedup_khov_vs_naive
    ));
    json.push_str("  },\n");

    json.push_str("  \"panel1_rows\": [\n");
    for (idx, r) in p1.rows.iter().enumerate() {
        let comma = if idx + 1 < p1.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"mod4\":{},\"equiv_checked\":{},\"equiv_passed\":{},\"sq_passed\":{},\"t_table\":{},\"tmd_verified\":{},\"tmd_mean_probes\":{:.4},\"tmd_mean_ops\":{:.4},\"tmd_wall_ms\":{:.4},\"khov_verified\":{},\"khov_queries\":{},\"khov_ext_windows\":{},\"khov_total_ops\":{},\"naive_verified\":{},\"naive_scan_ops\":{},\"speedup_tmd_vs_naive\":{:.4},\"speedup_khov_vs_naive\":{:.4}}}{comma}\n",
            r.bits, r.p, r.mod4, r.equivariance_checked, r.equivariance_passed, r.square_invariance_passed,
            r.t_table, r.tmd_verified, r.tmd_mean_online_probes, r.tmd_mean_online_ops, r.tmd_wall_ms,
            r.khov_verified, r.khov_queries, r.khov_extracted_windows, r.khov_total_ops,
            r.naive_verified, r.naive_scan_ops, r.speedup_tmd_vs_naive, r.speedup_khov_vs_naive
        ));
    }
    json.push_str("  ],\n");

    // Panel 2
    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!("    \"lfsr_total\": {},\n", p2.lfsr_total));
    json.push_str(&format!(
        "    \"lfsr_exact_recovered\": {},\n",
        p2.lfsr_exact_recovered
    ));
    json.push_str(&format!(
        "    \"lfsr_min_auc\": {:.6},\n",
        p2.lfsr_min_auc
    ));
    json.push_str(&format!("    \"ec_total\": {},\n", p2.ec_total));
    json.push_str(&format!(
        "    \"ec_in_band_047_053\": {},\n",
        p2.ec_in_band_047_053
    ));
    json.push_str(&format!(
        "    \"ec_low_complexity_collapses\": {},\n",
        p2.ec_low_complexity_collapses
    ));
    json.push_str(&format!(
        "    \"ec_min_lc_over_n\": {:.6},\n",
        p2.ec_min_lc_over_n
    ));
    json.push_str(&format!(
        "    \"ec_max_lc_over_n\": {:.6},\n",
        p2.ec_max_lc_over_n
    ));
    json.push_str(&format!(
        "    \"ec_mean_lc_over_n\": {:.6},\n",
        p2.ec_mean_lc_over_n
    ));
    json.push_str(&format!(
        "    \"ec_lc_ols\": {},\n",
        fmt_ols(&p2.ec_lc_ols)
    ));
    json.push_str(&format!(
        "    \"ec_mean_half_split_auc\": {:.6}\n",
        p2.ec_mean_half_split_auc
    ));
    json.push_str("  },\n");

    json.push_str("  \"panel2_lfsr_rows\": [\n");
    for (idx, r) in p2.lfsr_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.lfsr_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"degree\":{},\"poly_hex\":\"{}\",\"seq_len\":{},\"bm_lc\":{},\"exact_poly_recovered\":{},\"predicted_bits\":{},\"correct_bits\":{},\"next_bit_acc\":{:.6},\"auc\":{:.6}}}{comma}\n",
            r.degree, r.poly_hex, r.seq_len, r.bm_lc_from_2d, r.exact_poly_recovered,
            r.predicted_bits, r.correct_bits, r.next_bit_acc, r.auc
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2_ec_rows\": [\n");
    for (idx, r) in p2.ec_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.ec_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"order\":{},\"seq_len\":{},\"lc_full\":{},\"lc_over_n\":{:.6},\"lc_over_len\":{:.6},\"bm_verified\":{},\"half_split_acc\":{:.6},\"half_split_auc\":{:.6}}}{comma}\n",
            r.bits, r.p, r.order, r.seq_len, r.lc_full, r.lc_over_n, r.lc_over_len,
            r.bm_verified, r.half_split_acc, r.half_split_auc
        ));
    }
    json.push_str("  ],\n");

    // Panel 3
    json.push_str("  \"panel3_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p3.total_curves));
    json.push_str(&format!("    \"p3mod4_curves\": {},\n", p3.p3mod4_curves));
    json.push_str(&format!(
        "    \"total_neg1_checked\": {},\n",
        p3.total_neg1_checked
    ));
    json.push_str(&format!(
        "    \"total_neg1_agreed\": {},\n",
        p3.total_neg1_agreed
    ));
    json.push_str(&format!(
        "    \"total_rand_c_checked\": {},\n",
        p3.total_rand_c_checked
    ));
    json.push_str(&format!(
        "    \"total_rand_c_agreed\": {},\n",
        p3.total_rand_c_agreed
    ));
    json.push_str(&format!(
        "    \"pooled_rand_c_rate\": {:.6},\n",
        p3.pooled_rand_c_rate
    ));
    json.push_str(&format!(
        "    \"pooled_rand_c_z\": {:.6},\n",
        p3.pooled_rand_c_z
    ));
    json.push_str(&format!(
        "    \"max_bit_group_abs_z\": {:.6},\n",
        p3.max_bit_group_abs_z
    ));
    json.push_str(&format!(
        "    \"max_curve_abs_z\": {:.6},\n",
        p3.max_curve_abs_z
    ));
    json.push_str(&format!(
        "    \"rand_c_mi_bc_bits\": {:.8},\n",
        p3.rand_c_mi_bc_bits
    ));
    json.push_str(&format!(
        "    \"total_window_targets\": {},\n",
        p3.total_window_targets
    ));
    json.push_str(&format!(
        "    \"auc_hw_vs_kmsb\": {:.6},\n",
        p3.auc_hw_vs_kmsb
    ));
    json.push_str(&format!(
        "    \"auc_hw_vs_klsb\": {:.6},\n",
        p3.auc_hw_vs_klsb
    ));
    json.push_str(&format!(
        "    \"auc_prefix8_vs_kmsb\": {:.6},\n",
        p3.auc_prefix8_vs_kmsb
    ));
    json.push_str(&format!(
        "    \"auc_prefix8_vs_klsb\": {:.6},\n",
        p3.auc_prefix8_vs_klsb
    ));
    json.push_str(&format!(
        "    \"auc_trans_vs_kmsb\": {:.6},\n",
        p3.auc_trans_vs_kmsb
    ));
    json.push_str(&format!(
        "    \"auc_trans_vs_klsb\": {:.6},\n",
        p3.auc_trans_vs_klsb
    ));
    json.push_str(&format!(
        "    \"mi_bc_hw_vs_kmsb\": {:.8},\n",
        p3.mi_bc_hw_vs_kmsb
    ));
    json.push_str(&format!(
        "    \"mi_bc_hw_vs_klsb\": {:.8},\n",
        p3.mi_bc_hw_vs_klsb
    ));
    json.push_str(&format!(
        "    \"mi_bc_prefix_vs_kmsb\": {:.8},\n",
        p3.mi_bc_prefix_vs_kmsb
    ));
    json.push_str(&format!(
        "    \"mi_bc_prefix_vs_klsb\": {:.8},\n",
        p3.mi_bc_prefix_vs_klsb
    ));
    json.push_str(&format!(
        "    \"mi_bc_trans_vs_kmsb\": {:.8},\n",
        p3.mi_bc_trans_vs_kmsb
    ));
    json.push_str(&format!(
        "    \"mi_bc_trans_vs_klsb\": {:.8},\n",
        p3.mi_bc_trans_vs_klsb
    ));
    json.push_str(&format!(
        "    \"max_window_mi_bc\": {:.8},\n",
        p3.max_window_mi_bc
    ));
    json.push_str(&format!(
        "    \"min_window_auc\": {:.6},\n",
        p3.min_window_auc
    ));
    json.push_str(&format!(
        "    \"max_window_auc\": {:.6}\n",
        p3.max_window_auc
    ));
    json.push_str("  },\n");

    json.push_str("  \"panel3_rows\": [\n");
    for (idx, r) in p3.rows.iter().enumerate() {
        let comma = if idx + 1 < p3.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"mod4\":{},\"order\":{},\"neg1_checked\":{},\"neg1_agreed\":{},\"rand_c_checked\":{},\"rand_c_agreed\":{},\"rand_c_rate\":{:.6},\"rand_c_z\":{:.6}}}{comma}\n",
            r.bits, r.p, r.mod4, r.order, r.neg1_checked, r.neg1_agreed,
            r.rand_c_checked, r.rand_c_agreed, r.rand_c_rate, r.rand_c_z
        ));
    }
    json.push_str("  ],\n");

    // Panel 4
    json.push_str("  \"panel4_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p4.total_curves));
    json.push_str(&format!(
        "    \"rho_total_solves\": {},\n",
        p4.rho_total_solves
    ));
    json.push_str(&format!(
        "    \"rho_verified_solves\": {},\n",
        p4.rho_verified_solves
    ));
    json.push_str(&format!(
        "    \"rho_fmul_ols\": {},\n",
        fmt_ols(&p4.rho_fmul_ols)
    ));
    json.push_str(&format!(
        "    \"rho_ops30_ols\": {},\n",
        fmt_ols(&p4.rho_ops30_ols)
    ));
    json.push_str(&format!(
        "    \"rho_max_peak_bytes\": {},\n",
        p4.rho_max_peak_bytes
    ));
    json.push_str(&format!(
        "    \"win_bsgs_verified\": {},\n",
        p4.win_bsgs_verified
    ));
    json.push_str(&format!(
        "    \"win_bsgs_fmul_ols\": {},\n",
        fmt_ols(&p4.win_bsgs_fmul_ols)
    ));
    json.push_str(&format!(
        "    \"win_bsgs_ops30_ols\": {},\n",
        fmt_ols(&p4.win_bsgs_ops30_ols)
    ));
    json.push_str(&format!(
        "    \"win_bsgs_max_peak_bytes\": {},\n",
        p4.win_bsgs_max_peak_bytes
    ));
    json.push_str(&format!(
        "    \"rho_wins_all_curves\": {},\n",
        p4.rho_wins_all_curves
    ));
    json.push_str(&format!(
        "    \"mean_fmul_overhead_vs_rho\": {:.4},\n",
        p4.mean_fmul_overhead_vs_rho
    ));
    json.push_str(&format!(
        "    \"min_fmul_overhead_vs_rho\": {:.4},\n",
        p4.min_fmul_overhead_vs_rho
    ));
    json.push_str(&format!(
        "    \"mean_ec_fmul_overhead_vs_rho\": {:.4},\n",
        p4.mean_ec_fmul_overhead_vs_rho
    ));
    json.push_str(&format!(
        "    \"bits_18_mean_fmul_overhead\": {:.4},\n",
        p4.bits_18_mean_fmul_overhead
    ));
    json.push_str(&format!(
        "    \"equiv_probe_recoveries\": {}\n",
        p4.equiv_probe_recoveries
    ));
    json.push_str("  },\n");

    json.push_str("  \"panel4_rows\": [\n");
    for (idx, r) in p4.rows.iter().enumerate() {
        let comma = if idx + 1 < p4.rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"order\":{},\"rho_verified_count\":{},\"rho_mean_fmul\":{:.2},\"rho_mean_ops30\":{:.2},\"rho_mean_wall_ms\":{:.4},\"rho_peak_bytes\":{},\"win_bsgs_verified\":{},\"win_bsgs_total_fmul\":{},\"win_bsgs_ec_fmul\":{},\"win_bsgs_ops30\":{},\"win_bsgs_wall_ms\":{:.4},\"win_bsgs_peak_bytes\":{},\"fmul_overhead_vs_rho\":{:.4},\"ec_fmul_overhead_vs_rho\":{:.4},\"ops30_overhead_vs_rho\":{:.4},\"equiv_probe_recovered\":{},\"equiv_probe_fmul\":{}}}{comma}\n",
            r.bits, r.p, r.order, r.rho_verified_count, r.rho_mean_fmul, r.rho_mean_ops30,
            r.rho_mean_wall_ms, r.rho_peak_bytes, r.win_bsgs_verified, r.win_bsgs_total_fmul,
            r.win_bsgs_ec_fmul, r.win_bsgs_ops30, r.win_bsgs_wall_ms, r.win_bsgs_peak_bytes,
            r.fmul_overhead_vs_rho, r.ec_fmul_overhead_vs_rho, r.ops30_overhead_vs_rho,
            r.equiv_probe_recovered, r.equiv_probe_fmul
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    let out_p = Path::new(&out_path);
    if let Some(parent) = out_p.parent() {
        fs::create_dir_all(parent).expect("failed to create out dir");
    }
    fs::write(out_p, json).expect("failed to write output JSON");

    eprintln!(
        "Wave 86D done in {:.3}s | P1: eq={}/{}, tmd={}/{} (OLS {:.4}), khov={}/{} | P2: lfsr={}/{} (min AUC {:.4}), ec_band={}/{} (LC OLS {:.4}) | P3: neg1={}/{}, rand_c={:.4} (Z={:+.2}, MI={:.6}), W24 AUC=[{:.4},{:.4}] MI<={:.6} | P4: rho={}/{} (OLS {:.4}), win_bsgs={}/{} ({:.1}x fmul), probe={}/{}",
        total_wall_s,
        p1.total_equivariance_passed,
        p1.total_equivariance_checked,
        p1.tmd_recovered,
        p1.total_primes,
        p1.tmd_online_ops_ols.slope,
        p1.khov_recovered,
        p1.total_primes,
        p2.lfsr_exact_recovered,
        p2.lfsr_total,
        p2.lfsr_min_auc,
        p2.ec_in_band_047_053,
        p2.ec_total,
        p2.ec_lc_ols.slope,
        p3.total_neg1_agreed,
        p3.total_neg1_checked,
        p3.pooled_rand_c_rate,
        p3.pooled_rand_c_z,
        p3.rand_c_mi_bc_bits,
        p3.min_window_auc,
        p3.max_window_auc,
        p3.max_window_mi_bc,
        p4.rho_verified_solves,
        p4.rho_total_solves,
        p4.rho_ops30_ols.slope,
        p4.win_bsgs_verified,
        p4.total_curves,
        p4.mean_fmul_overhead_vs_rho,
        p4.equiv_probe_recoveries,
        p4.total_curves
    );
}
