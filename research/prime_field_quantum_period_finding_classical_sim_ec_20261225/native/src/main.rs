#![forbid(unsafe_code)]

mod ec;
mod panels;
mod quantum;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use panels::{
    run_panel1a_simon, run_panel1b_shor, run_panel2_classical_controls,
    run_panel3a_subbirthday_flatness, run_panel3b_entanglement, run_panel4_benchmarks,
    SeedsConfig,
};

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for {}", key))
}

fn extract_f64(json: &str, key: &str) -> f64 {
    let needle = format!("\"{}\"", key);
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(after.len());
    after[..end]
        .parse::<f64>()
        .unwrap_or_else(|_| panic!("invalid f64 for {}", key))
}

fn extract_vec_u64(json: &str, section: &str, key: &str) -> Vec<u64> {
    let sec_needle = format!("\"{}\"", section);
    let sec_pos = json
        .find(&sec_needle)
        .unwrap_or_else(|| panic!("missing section {}", section));
    let sec_slice = &json[sec_pos..];
    let key_needle = format!("\"{}\"", key);
    let pos = sec_slice
        .find(&key_needle)
        .unwrap_or_else(|| panic!("missing key {} in {}", key, section));
    let rest = &sec_slice[pos + key_needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb + 1..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + 1 + rb];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("invalid u64 array element"))
        .collect()
}

fn extract_vec_f64(json: &str, section: &str, key: &str) -> Vec<f64> {
    let sec_needle = format!("\"{}\"", section);
    let sec_pos = json
        .find(&sec_needle)
        .unwrap_or_else(|| panic!("missing section {}", section));
    let sec_slice = &json[sec_pos..];
    let key_needle = format!("\"{}\"", key);
    let pos = sec_slice
        .find(&key_needle)
        .unwrap_or_else(|| panic!("missing key {} in {}", key, section));
    let rest = &sec_slice[pos + key_needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb + 1..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + 1 + rb];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<f64>().expect("invalid f64 array element"))
        .collect()
}

fn parse_seeds(json: &str) -> SeedsConfig {
    SeedsConfig {
        master_seed: extract_u64(json, "master_seed"),
        s_simon_inst: extract_u64(json, "panel1a_simon_instances"),
        s_simon_qmeas: extract_u64(json, "panel1a_simon_quantum_measure"),
        s_simon_class: extract_u64(json, "panel1a_simon_classical_birthday"),
        s_small_curves: extract_u64(json, "panel1b_small_ec_curves"),
        s_shor_targets: extract_u64(json, "panel1b_shor_targets"),
        s_shor_measure: extract_u64(json, "panel1b_shor_measure"),
        s_linphase_primes: extract_u64(json, "panel2_linear_phase_primes"),
        s_linphase_secrets: extract_u64(json, "panel2_linear_phase_secrets"),
        s_cold_curves: extract_u64(json, "panel3a_cold_curves"),
        s_cold_targets: extract_u64(json, "panel3a_cold_targets"),
        s_subbday_samples: extract_u64(json, "panel3a_subbirthday_samples"),
        s_freq_probes: extract_u64(json, "panel3a_frequency_probes"),
        s_ent_controls: extract_u64(json, "panel3b_entanglement_controls"),
        s_rho_targets: extract_u64(json, "panel4_rho_targets"),
        s_rho_walks: extract_u64(json, "panel4_rho_walks"),
        simon_n_schedule: extract_vec_u64(json, "panel1a_simon_params", "n_schedule")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        simon_instances_per_n: extract_u64(json, "instances_per_n") as usize,
        small_prime_schedule: extract_vec_u64(json, "panel1b_small_ec_params", "prime_schedule"),
        small_max_order: extract_u64(json, "max_order"),
        linphase_bit_schedule: extract_vec_u64(json, "panel2_linear_phase_params", "bit_schedule")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        cold_bit_schedule: extract_vec_u64(json, "panel3a_cold_params", "bit_schedule")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        sub_birthday_exponent: extract_f64(json, "sub_birthday_exponent"),
        ridge_probe_count: extract_u64(json, "ridge_probe_count") as usize,
        offridge_probe_count: extract_u64(json, "offridge_probe_count") as usize,
        search_candidate_count: extract_u64(json, "search_candidate_count") as usize,
        mi_bins: extract_u64(json, "mi_bins") as usize,
        bond_fractions: extract_vec_f64(json, "panel3b_mps_params", "bond_fractions"),
        low_rank_control_image_size: extract_u64(json, "low_rank_control_image_size") as usize,
        rho_walk_width: extract_u64(json, "walk_width") as usize,
        rho_targets_per_curve: extract_u64(json, "targets_per_curve") as usize,
    }
}

struct AllResults {
    p1a: panels::Panel1AResult,
    p1b: panels::Panel1BResult,
    p2: panels::Panel2Result,
    p3a: panels::Panel3AResult,
    p3b: panels::Panel3BResult,
    p4: panels::Panel4Result,
    total_wall_ms: f64,
}

fn format_results_json(cfg: &SeedsConfig, res: &AllResults) -> String {
    let p1a = &res.p1a;
    let p1b = &res.p1b;
    let p2 = &res.p2;
    let p3a = &res.p3a;
    let p3b = &res.p3b;
    let p4 = &res.p4;
    let total_wall_ms = res.total_wall_ms;
    let mut out = String::with_capacity(65536);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-QUANTUM-PERIOD-FINDING-SHOR-SIMON-CLASSICAL-SIM-EC-20261225\",\n");
    out.push_str("  \"experiment_id\": \"EXP-PQPF-001\",\n");
    out.push_str(&format!("  \"master_seed\": {},\n", cfg.master_seed));
    out.push_str(&format!("  \"total_wall_ms\": {:.3},\n", total_wall_ms));

    // Panel 1A summary & rows
    out.push_str("  \"panel1a_summary\": {\n");
    out.push_str(&format!("    \"total_instances\": {},\n", p1a.total_instances));
    out.push_str(&format!("    \"verified_count\": {},\n", p1a.verified_count));
    out.push_str(&format!(
        "    \"classical_verified_count\": {},\n",
        p1a.classical_verified_count
    ));
    out.push_str(&format!(
        "    \"quantum_query_ols_in_n\": {:.6},\n",
        p1a.quantum_query_ols_in_n
    ));
    out.push_str(&format!(
        "    \"quantum_query_ols_ci\": {:.6},\n",
        p1a.quantum_query_ols_ci
    ));
    out.push_str(&format!(
        "    \"classical_query_ols_in_n\": {:.6},\n",
        p1a.classical_query_ols_in_n
    ));
    out.push_str(&format!(
        "    \"classical_query_ols_ci\": {:.6},\n",
        p1a.classical_query_ols_ci
    ));
    out.push_str(&format!(
        "    \"max_off_ortho_prob\": {:.3e},\n",
        p1a.max_off_ortho_prob
    ));
    out.push_str(&format!(
        "    \"max_unitarity_err\": {:.3e},\n",
        p1a.max_unitarity_err
    ));
    out.push_str(&format!(
        "    \"mean_quantum_excess_over_n\": {:.6},\n",
        p1a.mean_quantum_excess_over_n
    ));
    out.push_str(&format!("    \"wall_ms\": {:.3}\n", p1a.wall_ms));
    out.push_str("  },\n");

    out.push_str("  \"panel1a_rows\": [\n");
    for (i, r) in p1a.rows.iter().enumerate() {
        let comma = if i + 1 < p1a.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"n\": {}, \"instance_idx\": {}, \"secret_s\": {}, \"recovered_s\": {}, \"verified\": {}, \"quantum_queries\": {}, \"classical_queries\": {}, \"max_off_ortho_prob\": {:.3e}, \"max_unitarity_err\": {:.3e}}}{}\n",
            r.n, r.instance_idx, r.secret_s, r.recovered_s, r.verified, r.quantum_queries, r.classical_queries, r.max_off_ortho_prob, r.max_unitarity_err, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 1B summary & rows
    out.push_str("  \"panel1b_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p1b.total_curves));
    out.push_str(&format!("    \"verified_count\": {},\n", p1b.verified_count));
    out.push_str(&format!(
        "    \"max_ridge_prob_err\": {:.3e},\n",
        p1b.max_ridge_prob_err
    ));
    out.push_str(&format!(
        "    \"max_offridge_prob\": {:.3e},\n",
        p1b.max_offridge_prob
    ));
    out.push_str(&format!(
        "    \"max_prob_sum_err\": {:.3e},\n",
        p1b.max_prob_sum_err
    ));
    out.push_str(&format!("    \"wall_ms\": {:.3}\n", p1b.wall_ms));
    out.push_str("  },\n");

    out.push_str("  \"panel1b_rows\": [\n");
    for (i, r) in p1b.rows.iter().enumerate() {
        let comma = if i + 1 < p1b.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"curve_idx\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"secret_k\": {}, \"recovered_k\": {}, \"verified\": {}, \"measured_u\": {}, \"measured_v\": {}, \"ridge_count\": {}, \"offridge_count\": {}, \"max_ridge_prob_err\": {:.3e}, \"max_offridge_prob\": {:.3e}, \"prob_sum_err\": {:.3e}, \"v_nonzero_prob\": {:.6}, \"quantum_measurements\": {}}}{}\n",
            r.curve_idx, r.p, r.a, r.b, r.order, r.secret_k, r.recovered_k, r.verified, r.measured_u, r.measured_v, r.ridge_count, r.offridge_count, r.max_ridge_prob_err, r.max_offridge_prob, r.prob_sum_err, r.v_nonzero_prob, r.quantum_measurements, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 2 summary & rows
    out.push_str("  \"panel2_summary\": {\n");
    out.push_str(&format!("    \"dft_total\": {},\n", p2.dft_total));
    out.push_str(&format!("    \"dft_verified\": {},\n", p2.dft_verified));
    out.push_str(&format!("    \"dft_oracle_ols\": {:.6},\n", p2.dft_oracle_ols));
    out.push_str(&format!(
        "    \"dft_oracle_ols_ci\": {:.6},\n",
        p2.dft_oracle_ols_ci
    ));
    out.push_str(&format!("    \"dft_flops_ols\": {:.6},\n", p2.dft_flops_ols));
    out.push_str(&format!("    \"linear_total\": {},\n", p2.linear_total));
    out.push_str(&format!("    \"linear_verified\": {},\n", p2.linear_verified));
    out.push_str(&format!(
        "    \"linear_query_ols\": {:.6},\n",
        p2.linear_query_ols
    ));
    out.push_str(&format!("    \"wall_ms\": {:.3}\n", p2.wall_ms));
    out.push_str("  },\n");

    out.push_str("  \"panel2_dft_rows\": [\n");
    for (i, r) in p2.dft_rows.iter().enumerate() {
        let comma = if i + 1 < p2.dft_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"curve_idx\": {}, \"p\": {}, \"order\": {}, \"secret_k\": {}, \"recovered_k\": {}, \"verified\": {}, \"oracle_ops\": {}, \"dft_complex_muls\": {}, \"ram_bytes\": {}, \"peak_power\": {:.6}}}{}\n",
            r.curve_idx, r.p, r.order, r.secret_k, r.recovered_k, r.verified, r.oracle_ops, r.dft_complex_muls, r.ram_bytes, r.peak_power, comma
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel2_linear_rows\": [\n");
    for (i, r) in p2.linear_rows.iter().enumerate() {
        let comma = if i + 1 < p2.linear_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"secret_k\": {}, \"recovered_k\": {}, \"verified\": {}, \"queries\": {}}}{}\n",
            r.idx, r.bits, r.p, r.secret_k, r.recovered_k, r.verified, r.queries, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 3A summary & rows
    out.push_str("  \"panel3a_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p3a.total_curves));
    out.push_str(&format!(
        "    \"collision_free_runs\": {},\n",
        p3a.collision_free_runs
    ));
    out.push_str(&format!(
        "    \"rare_collision_runs\": {},\n",
        p3a.rare_collision_runs
    ));
    out.push_str(&format!(
        "    \"total_collision_free_fibers\": {},\n",
        p3a.total_collision_free_fibers
    ));
    out.push_str(&format!(
        "    \"max_cf_fiber_snr_dev\": {:.3e},\n",
        p3a.max_cf_fiber_snr_dev
    ));
    out.push_str(&format!(
        "    \"max_cf_fiber_power_dev\": {:.3e},\n",
        p3a.max_cf_fiber_power_dev
    ));
    out.push_str(&format!(
        "    \"incoh_solved_count\": {},\n",
        p3a.incoh_solved_count
    ));
    out.push_str(&format!(
        "    \"incoh_cf_solved_count\": {},\n",
        p3a.incoh_cf_solved_count
    ));
    out.push_str(&format!(
        "    \"coord_solved_count\": {},\n",
        p3a.coord_solved_count
    ));
    out.push_str(&format!(
        "    \"mean_incoh_auc\": {:.6},\n",
        p3a.mean_incoh_auc
    ));
    out.push_str(&format!(
        "    \"mean_incoh_mi_bc\": {:.6},\n",
        p3a.mean_incoh_mi_bc
    ));
    out.push_str(&format!(
        "    \"mean_coord_auc\": {:.6},\n",
        p3a.mean_coord_auc
    ));
    out.push_str(&format!(
        "    \"mean_coord_mi_bc\": {:.6},\n",
        p3a.mean_coord_mi_bc
    ));
    out.push_str(&format!("    \"wall_ms\": {:.3}\n", p3a.wall_ms));
    out.push_str("  },\n");

    out.push_str("  \"panel3a_rows\": [\n");
    for (i, r) in p3a.rows.iter().enumerate() {
        let comma = if i + 1 < p3a.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"secret_k\": {}, \"sample_m\": {}, \"distinct_fibers\": {}, \"collisions\": {}, \"collision_free\": {}, \"collision_free_fiber_count\": {}, \"max_cf_fiber_snr_dev\": {:.3e}, \"max_cf_fiber_power_dev\": {:.3e}, \"incoh_auc\": {:.6}, \"incoh_mi_bc\": {:.6}, \"incoh_solved\": {}, \"coord_auc\": {:.6}, \"coord_mi_bc\": {:.6}, \"coord_solved\": {}}}{}\n",
            r.curve_idx, r.bits, r.p, r.order, r.secret_k, r.sample_m, r.distinct_fibers, r.collisions, r.collision_free, r.collision_free_fiber_count, r.max_cf_fiber_snr_dev, r.max_cf_fiber_power_dev, r.incoh_auc, r.incoh_mi_bc, r.incoh_solved, r.coord_auc, r.coord_mi_bc, r.coord_solved, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 3B summary, controls & rows
    out.push_str("  \"panel3b_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p3b.total_curves));
    out.push_str(&format!(
        "    \"full_rank_count\": {},\n",
        p3b.full_rank_count
    ));
    out.push_str(&format!(
        "    \"any_exceeds_ey_bound\": {},\n",
        p3b.any_exceeds_ey_bound
    ));
    out.push_str(&format!("    \"max_sv_err\": {:.3e},\n", p3b.max_sv_err));
    out.push_str(&format!(
        "    \"max_entropy_err\": {:.3e},\n",
        p3b.max_entropy_err
    ));
    out.push_str(&format!(
        "    \"min_entropy_ratio\": {:.6},\n",
        p3b.min_entropy_ratio
    ));
    out.push_str(&format!(
        "    \"max_entropy_ratio\": {:.6},\n",
        p3b.max_entropy_ratio
    ));
    out.push_str(&format!("    \"mps_rank_ols\": {:.6},\n", p3b.mps_rank_ols));
    out.push_str(&format!("    \"wall_ms\": {:.3}\n", p3b.wall_ms));
    out.push_str("  },\n");

    out.push_str("  \"panel3b_controls\": [\n");
    for (i, c) in p3b.controls.iter().enumerate() {
        let comma = if i + 1 < p3b.controls.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"label\": \"{}\", \"dim_n\": {}, \"expected_rank\": {}, \"measured_rank\": {}, \"expected_entropy_bits\": {:.6}, \"measured_entropy_bits\": {:.6}, \"fidelity_at_expected_rank\": {:.6}, \"passed\": {}}}{}\n",
            c.label, c.dim_n, c.expected_rank, c.measured_rank, c.expected_entropy_bits, c.measured_entropy_bits, c.fidelity_at_expected_rank, c.passed, comma
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel3b_rows\": [\n");
    for (i, r) in p3b.rows.iter().enumerate() {
        let comma = if i + 1 < p3b.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"curve_idx\": {}, \"p\": {}, \"order\": {}, \"schmidt_rank\": {}, \"rank_saturates_n\": {}, \"frac_sv_equal_inv_sqrt_n\": {:.6}, \"max_sv_err\": {:.3e}, \"max_gram_offdiag\": {:.3e}, \"s_vn_bits\": {:.6}, \"log2_n_bits\": {:.6}, \"entropy_ratio\": {:.6}, \"fidelity_half\": {:.6}, \"fidelity_99\": {:.6}, \"max_ey_excess\": {:.3e}, \"chi_for_99pct\": {}}}{}\n",
            r.curve_idx, r.p, r.order, r.schmidt_rank, r.rank_saturates_n, r.frac_sv_equal_inv_sqrt_n, r.max_sv_err, r.max_gram_offdiag, r.s_vn_bits, r.log2_n_bits, r.entropy_ratio, r.fidelity_half, r.fidelity_99, r.max_ey_excess, r.chi_for_99pct, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 4 summary & rows
    out.push_str("  \"panel4_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p4.total_curves));
    out.push_str(&format!("    \"total_targets\": {},\n", p4.total_targets));
    out.push_str(&format!("    \"total_verified\": {},\n", p4.total_verified));
    out.push_str(&format!("    \"rho_ram_bytes\": {},\n", p4.rho_ram_bytes));
    out.push_str(&format!("    \"rho_ops_ols\": {:.6},\n", p4.rho_ops_ols));
    out.push_str(&format!(
        "    \"rho_ops_ols_ci\": {:.6},\n",
        p4.rho_ops_ols_ci
    ));
    out.push_str(&format!("    \"mean_s_rho\": {:.6},\n", p4.mean_s_rho));
    out.push_str(&format!(
        "    \"max_18b_dft_over_rho\": {:.3},\n",
        p4.max_18b_dft_over_rho
    ));
    out.push_str(&format!(
        "    \"max_18b_mps_over_rho\": {:.3},\n",
        p4.max_18b_mps_over_rho
    ));
    out.push_str(&format!(
        "    \"secp256k1_log2_n\": {:.6},\n",
        p4.secp256k1_log2_n
    ));
    out.push_str(&format!(
        "    \"secp256k1_rho_bits\": {:.6},\n",
        p4.secp256k1_rho_bits
    ));
    out.push_str(&format!(
        "    \"secp256k1_mps_bits\": {:.6},\n",
        p4.secp256k1_mps_bits
    ));
    out.push_str(&format!(
        "    \"secp256k1_dft_bits\": {:.6},\n",
        p4.secp256k1_dft_bits
    ));
    out.push_str(&format!(
        "    \"secp256k1_mps_excess_bits\": {:.6},\n",
        p4.secp256k1_mps_excess_bits
    ));
    out.push_str(&format!(
        "    \"secp256k1_dft_excess_bits\": {:.6},\n",
        p4.secp256k1_dft_excess_bits
    ));
    out.push_str(&format!("    \"wall_ms\": {:.3}\n", p4.wall_ms));
    out.push_str("  },\n");

    out.push_str("  \"panel4_rows\": [\n");
    for (i, r) in p4.rows.iter().enumerate() {
        let comma = if i + 1 < p4.rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"targets\": {}, \"verified\": {}, \"total_restarts\": {}, \"mean_ops\": {:.3}, \"mean_wall_ns\": {:.1}, \"full_dft_ops_bound\": {}, \"mps_chi_bound\": {}, \"subbday_m\": {}, \"dft_over_rho_ratio\": {:.3}, \"mps_over_rho_ratio\": {:.3}}}{}\n",
            r.curve_idx, r.bits, r.p, r.order, r.targets, r.verified, r.total_restarts, r.mean_ops, r.mean_wall_ns, r.full_dft_ops_bound, r.mps_chi_bound, r.subbday_m, r.dft_over_rho_ratio, r.mps_over_rho_ratio, comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");
    out
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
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
            other => panic!("unknown argument: {}", other),
        }
        i += 1;
    }

    let seeds_path = seeds_path.expect("--seeds PATH required");
    let out_path = out_path.expect("--out PATH required");
    let seeds_str = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = parse_seeds(&seeds_str);

    let t_all = Instant::now();
    let p1a = run_panel1a_simon(&cfg);
    let p1b = run_panel1b_shor(&cfg);
    let p2 = run_panel2_classical_controls(&cfg, &p1b.curves, &p1b.secrets);
    let p3a = run_panel3a_subbirthday_flatness(&cfg);
    let p3b = run_panel3b_entanglement(&cfg, &p1b.curves, &p1b.secrets);
    let p4 = run_panel4_benchmarks(&cfg, &p3a.cold_curves);
    let total_wall_ms = t_all.elapsed().as_secs_f64() * 1000.0;

    // Hard internal integrity assertions
    assert_eq!(p1a.verified_count, p1a.total_instances);
    assert!(p1a.max_off_ortho_prob < 1e-12);
    assert_eq!(p1b.verified_count, p1b.total_curves);
    assert!(p1b.max_ridge_prob_err < 1e-12);
    assert!(p1b.max_offridge_prob < 1e-12);
    assert_eq!(p2.dft_verified, p2.dft_total);
    assert_eq!(p2.linear_verified, p2.linear_total);
    assert!(p3a.max_cf_fiber_snr_dev < 1e-12);
    assert_eq!(p3a.incoh_cf_solved_count, 0);
    assert_eq!(p3b.full_rank_count, p3b.total_curves);
    assert_eq!(p3b.any_exceeds_ey_bound, 0);
    assert!(p3b.controls.iter().all(|c| c.passed));
    assert_eq!(p4.total_verified, p4.total_targets);

    let all_res = AllResults {
        p1a,
        p1b,
        p2,
        p3a,
        p3b,
        p4,
        total_wall_ms,
    };
    let json = format_results_json(&cfg, &all_res);
    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results.json");

    eprintln!(
        "Wave 100C complete in {:.3} ms | Simon {}/{} (OLS {:.4} vs class {:.4}) | Shor2D {}/{} (max_off {:.2e}) | FullDFT {}/{} (OLS {:.4}) | LinPhase {}/{} (OLS {:.4}) | SubBday cf={}/{} max|SNR-1|={:.2e} incoh_cf_solved={} | MPS full_rank={}/{} S_vN/log2N={:.6} | Rho {}/{} (OLS {:.4})",
        all_res.total_wall_ms,
        all_res.p1a.verified_count,
        all_res.p1a.total_instances,
        all_res.p1a.quantum_query_ols_in_n,
        all_res.p1a.classical_query_ols_in_n,
        all_res.p1b.verified_count,
        all_res.p1b.total_curves,
        all_res.p1b.max_offridge_prob,
        all_res.p2.dft_verified,
        all_res.p2.dft_total,
        all_res.p2.dft_oracle_ols,
        all_res.p2.linear_verified,
        all_res.p2.linear_total,
        all_res.p2.linear_query_ols,
        all_res.p3a.collision_free_runs,
        all_res.p3a.total_curves,
        all_res.p3a.max_cf_fiber_snr_dev,
        all_res.p3a.incoh_cf_solved_count,
        all_res.p3b.full_rank_count,
        all_res.p3b.total_curves,
        all_res.p3b.min_entropy_ratio,
        all_res.p4.total_verified,
        all_res.p4.total_targets,
        all_res.p4.rho_ops_ols
    );
}

#[cfg(test)]
mod tests {
    use crate::ec::{generate_prime_order_curve_for_prime, mod_inv, mod_mul, SplitMix64};
    use crate::panels::solve_pollard_rho_w16_neg;
    use crate::quantum::{apply_hadamard_n, apply_shor_2d_qft, jacobi_symmetric_eigenvalues, Complex, Gf2Basis};

    #[test]
    fn test_hadamard_involution_and_simon_cancellation() {
        let n = 6usize;
        let size = 1usize << n;
        let s = 0b101101u32;
        let x0 = 0b001010usize;
        let inv_sqrt2 = std::f64::consts::FRAC_1_SQRT_2;
        let mut st = vec![Complex::ZERO; size];
        st[x0] = Complex::new(inv_sqrt2, 0.0);
        st[x0 ^ s as usize] = Complex::new(inv_sqrt2, 0.0);
        apply_hadamard_n(&mut st, n);
        for (z, amp) in st.iter().enumerate() {
            let p = amp.norm_sq();
            if ((z as u32) & s).count_ones() & 1 == 1 {
                assert!(p < 1e-12);
            } else {
                assert!((p - 2.0 / size as f64).abs() < 1e-12);
            }
        }
        // Involution: H^{\otimes n} again recovers original coset state
        apply_hadamard_n(&mut st, n);
        assert!((st[x0].norm_sq() - 0.5).abs() < 1e-12);
        assert!((st[x0 ^ s as usize].norm_sq() - 0.5).abs() < 1e-12);
    }

    #[test]
    fn test_gf2_unique_kernel_recovery() {
        let n = 8usize;
        let secret = 0b1101_0110u32;
        let mut basis = Gf2Basis::new(n);
        for v in 1u32..(1u32 << n) {
            if (v & secret).count_ones() & 1 == 0 {
                basis.insert(v);
                if basis.rank() + 1 == n {
                    break;
                }
            }
        }
        assert_eq!(basis.solve_unique_nonzero_kernel(), Some(secret));
    }

    #[test]
    fn test_shor_2d_qft_exact_ridge_and_cancellation() {
        let mut rng = SplitMix64::new(42);
        let curve = generate_prime_order_curve_for_prime(19, Some(29), &mut rng, &[]);
        let n = curve.order as usize;
        let k = 7 % curve.order;
        let inv_sqrt_n = 1.0 / (n as f64).sqrt();
        let mut psi = vec![Complex::ZERO; n * n];
        for b in 0..n {
            let a = (curve.order + 3 - mod_mul(k, b as u64, curve.order)) % curve.order;
            psi[(a as usize) * n + b] = Complex::new(inv_sqrt_n, 0.0);
        }
        let (amps, _) = apply_shor_2d_qft(&psi, n);
        for u in 0..n {
            for v in 0..n {
                let p = amps[u * n + v].norm_sq();
                if (u as u64 + mod_mul(k, v as u64, curve.order)).is_multiple_of(curve.order) {
                    assert!((p - 1.0 / n as f64).abs() < 1e-12);
                } else {
                    assert!(p < 1e-12);
                }
            }
        }
    }

    #[test]
    fn test_jacobi_symmetric_eigenvalues_non_diagonal() {
        // 2x2 symmetric matrix [[2, 1], [1, 2]] has eigenvalues 3 and 1
        let mat = [2.0, 1.0, 1.0, 2.0];
        let evals = jacobi_symmetric_eigenvalues(&mat, 2);
        assert!((evals[0] - 3.0).abs() < 1e-12);
        assert!((evals[1] - 1.0).abs() < 1e-12);
    }

    #[test]
    fn test_pollard_rho_w16_solves_prime_order_curve() {
        let mut rng = SplitMix64::new(12345);
        let curve = generate_prime_order_curve_for_prime(1009, None, &mut rng, &[]);
        let k = 313 % curve.order;
        let q = curve.scalar_mul(k, curve.gen);
        let (k_rec, ops, _) = solve_pollard_rho_w16_neg(&curve, q, 16, &mut rng);
        assert_eq!(k_rec, k);
        assert!(ops > 0);
        assert_eq!(curve.scalar_mul(k_rec, curve.gen), q);
        let inv = mod_inv(3, curve.order).unwrap();
        assert_eq!(mod_mul(3, inv, curve.order), 1);
    }
}
