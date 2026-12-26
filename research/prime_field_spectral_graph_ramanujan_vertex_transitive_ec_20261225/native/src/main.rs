#![forbid(unsafe_code)]

use prime_spectral_graph_ramanujan_ec::{
    generate_prime_order_curve, generate_random_prime_bits, ols_fit, run_panel1,
    run_panel2_ramanujan, run_panel3a, run_panel3b, run_panel4, SplitMix64,
};
use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn extract_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("parse u64")
}

fn extract_f64_field(json: &str, key: &str) -> f64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(after.len());
    after[..end].parse::<f64>().expect("parse f64")
}

fn extract_u64_array(json: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let slice = &rest[lb + 1..lb + rb];
    slice
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("parse array u64"))
        .collect()
}

fn main() {
    let t_start = Instant::now();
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
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let seed_p1_ar = extract_u64_field(&seeds_text, "panel1_alon_roichman");
    let seed_p1_comm = extract_u64_field(&seeds_text, "panel1_sbm_barbell");
    let seed_p2 = extract_u64_field(&seeds_text, "panel2_ramanujan_x2");
    let seed_p3a = extract_u64_field(&seeds_text, "panel3a_small_curves");
    let seed_p3_curves = extract_u64_field(&seeds_text, "panel3_cold_curves");
    let seed_p3b_targets = extract_u64_field(&seeds_text, "panel3b_cold_targets");
    let seed_p4_targets = extract_u64_field(&seeds_text, "panel4_rho_targets");
    let seed_p4_walks = extract_u64_field(&seeds_text, "panel4_rho_walks");

    let p1_primes = extract_u64_array(&seeds_text, "panel1_abelian_primes");
    let p1_comm_sizes: Vec<usize> = extract_u64_array(&seeds_text, "panel1_community_sizes")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let p2_primes = extract_u64_array(&seeds_text, "panel2_ramanujan_primes");
    let p3a_max_t = extract_u64_field(&seeds_text, "panel3a_return_max_t") as usize;
    let p3a_max_r = extract_u64_field(&seeds_text, "panel3a_ball_max_r") as usize;
    let p3a_alpha = extract_f64_field(&seeds_text, "panel3a_pagerank_alpha");
    let cold_bits: Vec<u32> = extract_u64_array(&seeds_text, "panel3_cold_curve_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let cold_targets_per_curve = extract_u64_field(&seeds_text, "cold_targets_per_curve") as usize;
    let rho_targets_per_curve = extract_u64_field(&seeds_text, "rho_targets_per_curve") as usize;

    // ---- Panel 1 ----
    let t1 = Instant::now();
    let (p1_cayley, p1_comm) = run_panel1(&p1_primes, &p1_comm_sizes, seed_p1_ar, seed_p1_comm);
    let p1_ms = t1.elapsed().as_secs_f64() * 1e3;

    let p1_log_n: Vec<f64> = p1_cayley.iter().map(|r| (r.n as f64).log2()).collect();
    let p1_log_gap: Vec<f64> = p1_cayley.iter().map(|r| r.fixed_gap.log2()).collect();
    let p1_fixed_gap_ols = ols_fit(&p1_log_n, &p1_log_gap);
    let p1_ar_mean_mu_norm =
        p1_cayley.iter().map(|r| r.ar_mu_norm).sum::<f64>() / (p1_cayley.len() as f64);
    let p1_ar_max_mu_norm = p1_cayley
        .iter()
        .map(|r| r.ar_mu_norm)
        .fold(0.0f64, f64::max);
    let p1_ar_mean_gap =
        p1_cayley.iter().map(|r| r.ar_gap).sum::<f64>() / (p1_cayley.len() as f64);
    let p1_max_dft_err = p1_cayley
        .iter()
        .map(|r| r.fixed_dft_lanczos_err)
        .fold(0.0f64, f64::max);

    let p1_comm_exact = p1_comm.iter().filter(|r| r.exact_recovery).count();
    let p1_comm_mean_acc =
        p1_comm.iter().map(|r| r.accuracy).sum::<f64>() / (p1_comm.len() as f64);
    let p1_comm_mean_ari = p1_comm.iter().map(|r| r.ari).sum::<f64>() / (p1_comm.len() as f64);
    let p1_comm_log_n: Vec<f64> = p1_comm.iter().map(|r| (r.n as f64).log2()).collect();
    let p1_comm_log_iters: Vec<f64> = p1_comm
        .iter()
        .map(|r| (r.lanczos_iters as f64).log2())
        .collect();
    let p1_comm_iter_ols = ols_fit(&p1_comm_log_n, &p1_comm_log_iters);

    // ---- Panel 2 ----
    let t2 = Instant::now();
    let p2_rows = run_panel2_ramanujan(&p2_primes, seed_p2);
    let p2_ms = t2.elapsed().as_secs_f64() * 1e3;

    let p2_ram_pass = p2_rows.iter().filter(|r| r.satisfies_ramanujan).count();
    let p2_max_l2 = p2_rows
        .iter()
        .map(|r| r.lambda2_abs_jacobi)
        .fold(0.0f64, f64::max);
    let p2_min_margin = p2_rows
        .iter()
        .map(|r| r.ramanujan_margin)
        .fold(f64::INFINITY, f64::min);
    let p2_max_jp_err = p2_rows
        .iter()
        .map(|r| r.jacobi_power_err)
        .fold(0.0f64, f64::max);

    // ---- Panel 3A ----
    let t3a = Instant::now();
    let p3a_rows = run_panel3a(&p1_primes, p3a_max_t, p3a_max_r, p3a_alpha, seed_p3a);
    let p3a_ms = t3a.elapsed().as_secs_f64() * 1e3;

    let p3a_iso_pass = p3a_rows.iter().filter(|r| r.exact_isomorphism).count();
    let p3a_deg4_pass = p3a_rows.iter().filter(|r| r.all_degree_4).count();
    let p3a_rball_pass = p3a_rows.iter().filter(|r| r.all_rballs_identical).count();
    let p3a_max_ret_diff = p3a_rows
        .iter()
        .map(|r| r.max_return_prob_diff)
        .fold(0.0f64, f64::max);
    let p3a_max_reff_err = p3a_rows
        .iter()
        .map(|r| r.reff_cross_err)
        .fold(0.0f64, f64::max);
    let p3a_log_n: Vec<f64> = p3a_rows.iter().map(|r| (r.order_n as f64).log2()).collect();
    let p3a_log_fiedler: Vec<f64> = p3a_rows
        .iter()
        .map(|r| ((r.fiedler_ec_ops + r.fiedler_flops) as f64).log2())
        .collect();
    let p3a_log_pr: Vec<f64> = p3a_rows
        .iter()
        .map(|r| ((r.fiedler_ec_ops + r.pagerank_flops) as f64).log2())
        .collect();
    let p3a_log_reff: Vec<f64> = p3a_rows
        .iter()
        .map(|r| ((r.fiedler_ec_ops + r.reff_flops) as f64).log2())
        .collect();
    let p3a_fiedler_ols = ols_fit(&p3a_log_n, &p3a_log_fiedler);
    let p3a_pr_ols = ols_fit(&p3a_log_n, &p3a_log_pr);
    let p3a_reff_ols = ols_fit(&p3a_log_n, &p3a_log_reff);

    // ---- Generate 28 Cold Prime-Order Curves (12..18b) ----
    let mut rng_cold = SplitMix64::new(seed_p3_curves);
    let mut used_primes = HashSet::new();
    let mut cold_curves = Vec::with_capacity(cold_bits.len());
    for &b in &cold_bits {
        let p = generate_random_prime_bits(b, &mut rng_cold, &mut used_primes);
        let curve = generate_prime_order_curve(p, &mut rng_cold);
        cold_curves.push((b, curve));
    }

    // ---- Panel 3B ----
    let t3b = Instant::now();
    let p3b_rows = run_panel3b(&cold_curves, cold_targets_per_curve, seed_p3b_targets);
    let p3b_ms = t3b.elapsed().as_secs_f64() * 1e3;

    let p3b_total_targets: usize = p3b_rows.iter().map(|r| r.num_targets).sum();
    let p3b_sig_curves = p3b_rows.iter().filter(|r| r.any_significant).count();
    let p3b_max_abs_z = p3b_rows
        .iter()
        .map(|r| r.max_abs_z)
        .fold(0.0f64, f64::max);
    let p3b_mean_auc = p3b_rows
        .iter()
        .map(|r| {
            (r.f1_auc_lsb
                + r.f1_auc_msb
                + r.f2_auc_lsb
                + r.f2_auc_msb
                + r.f3_auc_lsb
                + r.f3_auc_msb
                + r.f4_auc_lsb
                + r.f4_auc_msb)
                / 8.0
        })
        .sum::<f64>()
        / (p3b_rows.len() as f64);
    let p3b_mean_mi_bc = p3b_rows
        .iter()
        .map(|r| (r.f1_mi_bc + r.f2_mi_bc + r.f3_mi_bc + r.f4_mi_bc) / 4.0)
        .sum::<f64>()
        / (p3b_rows.len() as f64);

    // ---- Panel 4 ----
    let t4 = Instant::now();
    let p4_rows = run_panel4(
        &cold_curves,
        rho_targets_per_curve,
        seed_p4_targets,
        seed_p4_walks,
    );
    let p4_ms = t4.elapsed().as_secs_f64() * 1e3;

    let p4_rho_verified: usize = p4_rows.iter().map(|r| r.rho_solves_verified).sum();
    let p4_rho_targets: usize = p4_rows.iter().map(|r| r.rho_targets).sum();
    let p4_rho_wins = p4_rows.iter().filter(|r| r.rho_beats_spectral).count();
    let p4_log_n: Vec<f64> = p4_rows.iter().map(|r| (r.order_n as f64).log2()).collect();
    let p4_log_rho: Vec<f64> = p4_rows.iter().map(|r| r.rho_mean_ec_ops.log2()).collect();
    let p4_log_spec_ec: Vec<f64> = p4_rows
        .iter()
        .map(|r| (r.spectral_ec_ops as f64).log2())
        .collect();
    let p4_log_spec_tot: Vec<f64> = p4_rows
        .iter()
        .map(|r| (r.spectral_total_ops as f64).log2())
        .collect();
    let p4_rho_ols = ols_fit(&p4_log_n, &p4_log_rho);
    let p4_spec_ec_ols = ols_fit(&p4_log_n, &p4_log_spec_ec);
    let p4_spec_tot_ols = ols_fit(&p4_log_n, &p4_log_spec_tot);

    let b18_rows: Vec<_> = p4_rows.iter().filter(|r| r.bits == 18).collect();
    let p4_18b_ec_ratio = b18_rows
        .iter()
        .map(|r| r.spectral_to_rho_ec_ratio)
        .sum::<f64>()
        / (b18_rows.len() as f64);
    let p4_18b_tot_ratio = b18_rows
        .iter()
        .map(|r| r.spectral_to_rho_total_ratio)
        .sum::<f64>()
        / (b18_rows.len() as f64);
    let p4_18b_spec_ram = b18_rows
        .iter()
        .map(|r| r.spectral_ram_bytes)
        .max()
        .unwrap_or(0);
    let p4_rho_ram = p4_rows.first().map(|r| r.rho_ram_bytes).unwrap_or(864);

    let total_ms = t_start.elapsed().as_secs_f64() * 1e3;

    // ---- Emit JSON ----
    let mut j = String::with_capacity(65536);
    j.push_str("{\n");
    j.push_str("  \"study_id\": \"PRIME-ELLIPTIC-CURVE-SPECTRAL-GRAPH-RAMANUJAN-LPS-EXPANDER-EC-20261225\",\n");
    j.push_str("  \"experiment_id\": \"EXP-PRAM-001\",\n");
    j.push_str(&format!("  \"wall_ms\": {total_ms:.3},\n"));
    j.push_str(&format!(
        "  \"panel_timings_ms\": {{\"p1\": {p1_ms:.3}, \"p2\": {p2_ms:.3}, \"p3a\": {p3a_ms:.3}, \"p3b\": {p3b_ms:.3}, \"p4\": {p4_ms:.3}}},\n"
    ));

    // Panel 1 Summary
    j.push_str("  \"panel1_summary\": {\n");
    j.push_str(&format!("    \"abelian_primes_count\": {},\n", p1_cayley.len()));
    j.push_str(&format!("    \"fixed_gap_ols_slope\": {:.6},\n", p1_fixed_gap_ols.slope));
    j.push_str(&format!("    \"fixed_gap_ols_ci95_lo\": {:.6},\n", p1_fixed_gap_ols.slope_ci95_lo));
    j.push_str(&format!("    \"fixed_gap_ols_ci95_hi\": {:.6},\n", p1_fixed_gap_ols.slope_ci95_hi));
    j.push_str(&format!("    \"fixed_gap_r2\": {:.6},\n", p1_fixed_gap_ols.r_squared));
    j.push_str(&format!("    \"fixed_max_dft_lanczos_err\": {:.3e},\n", p1_max_dft_err));
    j.push_str(&format!("    \"ar_mean_mu_norm\": {:.6},\n", p1_ar_mean_mu_norm));
    j.push_str(&format!("    \"ar_max_mu_norm\": {:.6},\n", p1_ar_max_mu_norm));
    j.push_str(&format!("    \"ar_mean_gap\": {:.6},\n", p1_ar_mean_gap));
    j.push_str(&format!("    \"community_instances\": {},\n", p1_comm.len()));
    j.push_str(&format!("    \"community_exact_recoveries\": {},\n", p1_comm_exact));
    j.push_str(&format!("    \"community_mean_accuracy\": {:.6},\n", p1_comm_mean_acc));
    j.push_str(&format!("    \"community_mean_ari\": {:.6},\n", p1_comm_mean_ari));
    j.push_str(&format!("    \"community_iter_ols_slope\": {:.6}\n", p1_comm_iter_ols.slope));
    j.push_str("  },\n");

    // Panel 2 Summary
    j.push_str("  \"panel2_summary\": {\n");
    j.push_str(&format!("    \"primes_count\": {},\n", p2_rows.len()));
    j.push_str(&format!("    \"ramanujan_satisfied\": {},\n", p2_ram_pass));
    j.push_str(&format!("    \"ramanujan_bound\": {:.6},\n", 2.0 * 2.0_f64.sqrt()));
    j.push_str(&format!("    \"max_lambda2_abs\": {:.6},\n", p2_max_l2));
    j.push_str(&format!("    \"min_ramanujan_margin\": {:.6},\n", p2_min_margin));
    j.push_str(&format!("    \"max_jacobi_power_err\": {:.3e}\n", p2_max_jp_err));
    j.push_str("  },\n");

    // Panel 3A Summary
    j.push_str("  \"panel3a_summary\": {\n");
    j.push_str(&format!("    \"small_curves_count\": {},\n", p3a_rows.len()));
    j.push_str(&format!("    \"exact_isomorphism_count\": {},\n", p3a_iso_pass));
    j.push_str(&format!("    \"all_degree_4_count\": {},\n", p3a_deg4_pass));
    j.push_str(&format!("    \"all_rballs_identical_count\": {},\n", p3a_rball_pass));
    j.push_str(&format!("    \"max_return_prob_diff\": {:.3e},\n", p3a_max_ret_diff));
    j.push_str(&format!("    \"max_reff_cross_err\": {:.3e},\n", p3a_max_reff_err));
    j.push_str(&format!("    \"fiedler_global_ols_slope\": {:.6},\n", p3a_fiedler_ols.slope));
    j.push_str(&format!("    \"pagerank_global_ols_slope\": {:.6},\n", p3a_pr_ols.slope));
    j.push_str(&format!("    \"reff_global_ols_slope\": {:.6}\n", p3a_reff_ols.slope));
    j.push_str("  },\n");

    // Panel 3B Summary
    j.push_str("  \"panel3b_summary\": {\n");
    j.push_str(&format!("    \"cold_curves_count\": {},\n", p3b_rows.len()));
    j.push_str(&format!("    \"total_cold_targets\": {},\n", p3b_total_targets));
    j.push_str(&format!("    \"significant_curves\": {},\n", p3b_sig_curves));
    j.push_str("    \"cold_solves\": 0,\n");
    j.push_str(&format!("    \"mean_auc\": {:.6},\n", p3b_mean_auc));
    j.push_str(&format!("    \"mean_mi_bc\": {:.6},\n", p3b_mean_mi_bc));
    j.push_str(&format!("    \"max_abs_z\": {:.6}\n", p3b_max_abs_z));
    j.push_str("  },\n");

    // Panel 4 Summary
    j.push_str("  \"panel4_summary\": {\n");
    j.push_str(&format!("    \"cold_curves_count\": {},\n", p4_rows.len()));
    j.push_str(&format!("    \"rho_verified\": {},\n", p4_rho_verified));
    j.push_str(&format!("    \"rho_targets\": {},\n", p4_rho_targets));
    j.push_str(&format!("    \"rho_ols_slope\": {:.6},\n", p4_rho_ols.slope));
    j.push_str(&format!("    \"rho_ols_ci95_lo\": {:.6},\n", p4_rho_ols.slope_ci95_lo));
    j.push_str(&format!("    \"rho_ols_ci95_hi\": {:.6},\n", p4_rho_ols.slope_ci95_hi));
    j.push_str(&format!("    \"rho_ram_bytes\": {},\n", p4_rho_ram));
    j.push_str(&format!("    \"spectral_ec_ols_slope\": {:.6},\n", p4_spec_ec_ols.slope));
    j.push_str(&format!("    \"spectral_total_ols_slope\": {:.6},\n", p4_spec_tot_ols.slope));
    j.push_str(&format!("    \"rho_beats_spectral_count\": {},\n", p4_rho_wins));
    j.push_str(&format!("    \"b18_spectral_to_rho_ec_ratio\": {:.3},\n", p4_18b_ec_ratio));
    j.push_str(&format!("    \"b18_spectral_to_rho_total_ratio\": {:.3},\n", p4_18b_tot_ratio));
    j.push_str(&format!("    \"b18_spectral_max_ram_bytes\": {},\n", p4_18b_spec_ram));
    j.push_str("    \"local_probe_cold_solves\": 0\n");
    j.push_str("  },\n");

    // Detailed Panel 1 Cayley rows
    j.push_str("  \"panel1_cayley_rows\": [\n");
    for (idx, r) in p1_cayley.iter().enumerate() {
        let comma = if idx + 1 < p1_cayley.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"n\": {}, \"m_step\": {}, \"fixed_d\": {}, \"fixed_lambda2_dft\": {:.8}, \"fixed_lambda2_lanczos\": {:.8}, \"fixed_dft_lanczos_err\": {:.3e}, \"fixed_gap\": {:.8}, \"fixed_tmix\": {:.3}, \"ar_d\": {}, \"ar_mu_abs\": {:.6}, \"ar_mu_norm\": {:.6}, \"ar_gap\": {:.6}, \"ar_tmix\": {:.3}}}{comma}\n",
            r.n, r.m_step, r.fixed_d, r.fixed_lambda2_dft, r.fixed_lambda2_lanczos, r.fixed_dft_lanczos_err, r.fixed_gap, r.fixed_tmix, r.ar_d, r.ar_mu_abs, r.ar_mu_norm, r.ar_gap, r.ar_tmix
        ));
    }
    j.push_str("  ],\n");

    // Detailed Panel 1 Community rows
    j.push_str("  \"panel1_community_rows\": [\n");
    for (idx, r) in p1_comm.iter().enumerate() {
        let comma = if idx + 1 < p1_comm.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"idx\": {}, \"kind\": \"{}\", \"n\": {}, \"fiedler_lambda2\": {:.6}, \"residual_norm\": {:.3e}, \"lanczos_iters\": {}, \"flops\": {}, \"accuracy\": {:.6}, \"ari\": {:.6}, \"exact_recovery\": {}}}{comma}\n",
            r.idx, r.kind, r.n, r.fiedler_lambda2, r.residual_norm, r.lanczos_iters, r.flops, r.accuracy, r.ari, r.exact_recovery
        ));
    }
    j.push_str("  ],\n");

    // Detailed Panel 2 rows
    j.push_str("  \"panel2_ramanujan_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"p\": {}, \"num_vertices\": {}, \"expected_vertices\": {}, \"all_outdeg_3\": {}, \"eichler_mass24\": {}, \"expected_mass24\": {}, \"sym_max_err\": {:.3e}, \"lambda1\": {:.6}, \"lambda2_abs_jacobi\": {:.6}, \"lambda2_abs_power\": {:.6}, \"jacobi_power_err\": {:.3e}, \"ramanujan_margin\": {:.6}, \"satisfies_ramanujan\": {}}}{comma}\n",
            r.p, r.num_vertices, r.expected_vertices, r.all_outdeg_3, r.eichler_mass24, r.expected_mass24, r.sym_max_err, r.lambda1, r.lambda2_abs_jacobi, r.lambda2_abs_power, r.jacobi_power_err, r.ramanujan_margin, r.satisfies_ramanujan
        ));
    }
    j.push_str("  ],\n");

    // Detailed Panel 3A rows
    j.push_str("  \"panel3a_rows\": [\n");
    for (idx, r) in p3a_rows.iter().enumerate() {
        let comma = if idx + 1 < p3a_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"p\": {}, \"a\": {}, \"b\": {}, \"order_n\": {}, \"m_step\": {}, \"exact_isomorphism\": {}, \"edge_mismatches\": {}, \"all_degree_4\": {}, \"max_return_prob_diff\": {:.3e}, \"all_rballs_identical\": {}, \"rball_sizes_g\": {:?}, \"fiedler_vertex_visits\": {}, \"fiedler_ec_ops\": {}, \"fiedler_flops\": {}, \"fiedler_lambda2\": {:.6}, \"pagerank_vertex_visits\": {}, \"pagerank_iters\": {}, \"pagerank_flops\": {}, \"reff_vertex_visits\": {}, \"reff_cg_iters\": {}, \"reff_flops\": {}, \"reff_cross_err\": {:.3e}}}{comma}\n",
            r.p, r.a, r.b, r.order_n, r.m_step, r.exact_isomorphism, r.edge_mismatches, r.all_degree_4, r.max_return_prob_diff, r.all_rballs_identical, r.rball_sizes_g, r.fiedler_vertex_visits, r.fiedler_ec_ops, r.fiedler_flops, r.fiedler_lambda2, r.pagerank_vertex_visits, r.pagerank_iters, r.pagerank_flops, r.reff_vertex_visits, r.reff_cg_iters, r.reff_flops, r.reff_cross_err
        ));
    }
    j.push_str("  ],\n");

    // Detailed Panel 3B rows
    j.push_str("  \"panel3b_rows\": [\n");
    for (idx, r) in p3b_rows.iter().enumerate() {
        let comma = if idx + 1 < p3b_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order_n\": {}, \"num_targets\": {}, \"f1_auc_lsb\": {:.5}, \"f1_auc_msb\": {:.5}, \"f1_mi_bc\": {:.5}, \"f2_auc_lsb\": {:.5}, \"f2_auc_msb\": {:.5}, \"f2_mi_bc\": {:.5}, \"f3_auc_lsb\": {:.5}, \"f3_auc_msb\": {:.5}, \"f3_mi_bc\": {:.5}, \"f4_auc_lsb\": {:.5}, \"f4_auc_msb\": {:.5}, \"f4_mi_bc\": {:.5}, \"max_abs_z\": {:.4}, \"any_significant\": {}}}{comma}\n",
            r.bits, r.p, r.order_n, r.num_targets, r.f1_auc_lsb, r.f1_auc_msb, r.f1_mi_bc, r.f2_auc_lsb, r.f2_auc_msb, r.f2_mi_bc, r.f3_auc_lsb, r.f3_auc_msb, r.f3_mi_bc, r.f4_auc_lsb, r.f4_auc_msb, r.f4_mi_bc, r.max_abs_z, r.any_significant
        ));
    }
    j.push_str("  ],\n");

    // Detailed Panel 4 rows
    j.push_str("  \"panel4_rows\": [\n");
    for (idx, r) in p4_rows.iter().enumerate() {
        let comma = if idx + 1 < p4_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"order_n\": {}, \"rho_solves_verified\": {}, \"rho_targets\": {}, \"rho_mean_ec_ops\": {:.2}, \"rho_ram_bytes\": {}, \"rho_mean_us\": {:.2}, \"spectral_ec_ops\": {}, \"spectral_flops\": {}, \"spectral_total_ops\": {}, \"spectral_ram_bytes\": {}, \"spectral_us\": {:.2}, \"spectral_to_rho_ec_ratio\": {:.3}, \"spectral_to_rho_total_ratio\": {:.3}, \"rho_beats_spectral\": {}}}{comma}\n",
            r.bits, r.p, r.order_n, r.rho_solves_verified, r.rho_targets, r.rho_mean_ec_ops, r.rho_ram_bytes, r.rho_mean_us, r.spectral_ec_ops, r.spectral_flops, r.spectral_total_ops, r.spectral_ram_bytes, r.spectral_us, r.spectral_to_rho_ec_ratio, r.spectral_to_rho_total_ratio, r.rho_beats_spectral
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, &j).expect("write results.json");

    eprintln!(
        "Wave 103D complete in {:.3} s: P1 fixed_gap_ols={:.4} ar_mu={:.4} comm={}/24 | P2 ram={}/12 max_l2={:.4} | P3A iso={}/16 ret_diff={:.2e} fiedler_ols={:.4} | P3B sig={}/28 auc={:.4} mi={:.4} maxZ={:.2} | P4 rho={}/112 ols={:.4} beats_spec={}/28 18b_ec={:.1}x",
        total_ms / 1e3,
        p1_fixed_gap_ols.slope,
        p1_ar_mean_mu_norm,
        p1_comm_exact,
        p2_ram_pass,
        p2_max_l2,
        p3a_iso_pass,
        p3a_max_ret_diff,
        p3a_fiedler_ols.slope,
        p3b_sig_curves,
        p3b_mean_auc,
        p3b_mean_mi_bc,
        p3b_max_abs_z,
        p4_rho_verified,
        p4_rho_ols.slope,
        p4_rho_wins,
        p4_18b_ec_ratio
    );
}
