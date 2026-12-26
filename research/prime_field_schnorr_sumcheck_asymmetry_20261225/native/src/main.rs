#![forbid(unsafe_code)]

use prime_schnorr_sumcheck_asymmetry::ec::Curve;
use prime_schnorr_sumcheck_asymmetry::panel1::run_panel1;
use prime_schnorr_sumcheck_asymmetry::panel2::run_panel2;
use prime_schnorr_sumcheck_asymmetry::panel3::run_panel3;
use prime_schnorr_sumcheck_asymmetry::panel4::run_panel4;
use prime_schnorr_sumcheck_asymmetry::prng::{SeedStreams, SplitMix64};
use prime_schnorr_sumcheck_asymmetry::stats::OlsFit;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r_squared\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}}}",
        f.slope, f.intercept, f.r_squared, f.ci_low, f.ci_high
    )
}

fn main() {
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
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }

    let seeds_path = seeds_path.unwrap_or_else(|| PathBuf::from("SEEDS.json"));
    let out_path = out_path.unwrap_or_else(|| PathBuf::from("results/measurements.json"));

    let t_total = Instant::now();
    let streams = SeedStreams::from_file(&seeds_path).expect("load seeds manifest");

    // Generate 28 core prime-order curves (12b..18b, 4 per bit)
    let mut rng_core = SplitMix64::new(streams.get("curve_gen_12_18"));
    let mut core_curves = Vec::with_capacity(28);
    for bits in 12u32..=18u32 {
        for idx in 0..4usize {
            let id = format!("E{bits}b_{idx}");
            core_curves.push(Curve::generate_prime_order(id, bits, &mut rng_core));
        }
    }

    // Generate 5 HNP showcase prime-order curves (20b..24b, 1 per bit)
    let mut rng_show = SplitMix64::new(streams.get("curve_gen_20_24_hnp"));
    let mut showcase_curves = Vec::with_capacity(5);
    for bits in 20u32..=24u32 {
        let id = format!("E{bits}b_hnp");
        showcase_curves.push(Curve::generate_prime_order(id, bits, &mut rng_show));
    }

    // Panel 1
    let mut rng_p1_honest = SplitMix64::new(streams.get("panel1_schnorr_honest"));
    let mut rng_p1_rewind = SplitMix64::new(streams.get("panel1_schnorr_rewind"));
    let mut rng_p1_reuse = SplitMix64::new(streams.get("panel1_schnorr_reuse"));
    let mut rng_p1_hnp = SplitMix64::new(streams.get("panel1_hnp_biased"));
    let mut rng_boot1 = SplitMix64::new(streams.get("panel4_bootstrap_ci") ^ 0x1111);
    let p1 = run_panel1(
        &core_curves,
        &showcase_curves,
        &mut rng_p1_honest,
        &mut rng_p1_rewind,
        &mut rng_p1_reuse,
        &mut rng_p1_hnp,
        &mut rng_boot1,
    );

    // Panel 2
    let mut rng_p2_ipa = SplitMix64::new(streams.get("panel2_bulletproof_ipa"));
    let mut rng_p2_rew = SplitMix64::new(streams.get("panel2_ipa_rewind"));
    let mut rng_p2_sc = SplitMix64::new(streams.get("panel2_lfkn_sumcheck"));
    let p2 = run_panel2(&core_curves, &mut rng_p2_ipa, &mut rng_p2_rew, &mut rng_p2_sc);

    // Panel 3
    let mut rng_p3_hvzk = SplitMix64::new(streams.get("panel3_hvzk_transcripts"));
    let mut rng_p3_leaky = SplitMix64::new(streams.get("panel3_leaky_control"));
    let mut rng_p3_fold = SplitMix64::new(streams.get("panel3_folding_audit"));
    let p3 = run_panel3(&core_curves, &mut rng_p3_hvzk, &mut rng_p3_leaky, &mut rng_p3_fold);

    // Panel 4
    let mut rng_p4_targets = SplitMix64::new(streams.get("panel4_e2e_targets"));
    let mut rng_p4_walks = SplitMix64::new(streams.get("panel4_e2e_walks"));
    let mut rng_boot4 = SplitMix64::new(streams.get("panel4_bootstrap_ci"));
    let p4 = run_panel4(
        &core_curves,
        &mut rng_p4_targets,
        &mut rng_p4_walks,
        &mut rng_boot4,
    );

    let elapsed_s = t_total.elapsed().as_secs_f64();

    let falsifier_triggered = p3.hvzk_auc_worst_dev > 0.02
        || p3.hvzk_mi_bc_s_ck > 0.05
        || p4.schnorr_ols_fmul.slope < 0.40
        || p4.bp_ols_fmul.slope < 0.40
        || p4.rho_wins_all_cold_ip_fmul < 28
        || p4.hnp_ols_fmul.slope >= 0.20;

    // Emit clean deterministic JSON
    let mut json = String::with_capacity(64 * 1024);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-SCHNORR-SUMCHECK-INTERACTIVE-PROOF-ASYMMETRY-20261225\",\n");
    json.push_str("  \"experiment_id\": \"EXP-PSSI-001\",\n");
    json.push_str(&format!("  \"elapsed_s\": {elapsed_s:.4},\n"));
    json.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    json.push_str(&format!("  \"core_curves_count\": {},\n", core_curves.len()));
    json.push_str(&format!("  \"showcase_curves_count\": {},\n", showcase_curves.len()));

    // Top-level summary metrics matching EXP-PSSI-001.yaml
    json.push_str(&format!("  \"panel3_hvzk_auc\": {:.6},\n", p3.hvzk_auc_combined));
    json.push_str(&format!("  \"panel3_hvzk_mi_bc\": {:.6},\n", p3.hvzk_mi_bc_s_ck));
    json.push_str(&format!("  \"panel4_hnp_ols_slope\": {:.6},\n", p4.hnp_ols_fmul.slope));
    json.push_str(&format!("  \"panel4_rho_wins_all_cold_ip\": {},\n", p4.rho_wins_all_cold_ip_fmul));

    // Panel 1
    json.push_str("  \"panel1\": {\n");
    json.push_str(&format!("    \"honest_passed\": {},\n", p1.honest_passed));
    json.push_str(&format!("    \"honest_total\": {},\n", p1.honest_total));
    json.push_str(&format!("    \"honest_mean_verify_fmul_eq\": {:.3},\n", p1.honest_mean_verify_fmul_eq));
    json.push_str(&format!("    \"rewind_recovered\": {},\n", p1.rewind_recovered));
    json.push_str(&format!("    \"rewind_total\": {},\n", p1.rewind_total));
    json.push_str(&format!("    \"rewind_mean_ops\": {:.1},\n", p1.rewind_mean_ops));
    json.push_str(&format!("    \"nonce_reuse_recovered\": {},\n", p1.nonce_reuse_recovered));
    json.push_str(&format!("    \"nonce_reuse_total\": {},\n", p1.nonce_reuse_total));
    json.push_str(&format!("    \"nonce_reuse_mean_ops\": {:.1},\n", p1.nonce_reuse_mean_ops));
    json.push_str(&format!("    \"showcase_hnp_verified\": {},\n", p1.showcase_hnp_verified));
    json.push_str(&format!("    \"showcase_hnp_total\": {},\n", p1.showcase_hnp_total));
    json.push_str(&format!("    \"showcase_rho_verified\": {},\n", p1.showcase_rho_verified));
    json.push_str(&format!("    \"showcase_rho_total\": {},\n", p1.showcase_rho_total));
    json.push_str(&format!("    \"showcase_hnp_ols_fmul\": {},\n", fmt_ols(&p1.showcase_hnp_ols_fmul)));
    json.push_str(&format!("    \"showcase_rho_ols_fmul\": {},\n", fmt_ols(&p1.showcase_rho_ols_fmul)));
    json.push_str(&format!("    \"showcase_max_speedup_fmul\": {:.4},\n", p1.showcase_max_speedup_fmul));
    json.push_str(&format!("    \"showcase_max_speedup_wall\": {:.4},\n", p1.showcase_max_speedup_wall));
    json.push_str(&format!("    \"hit_swap_cap_count\": {},\n", p1.hit_swap_cap_count));
    json.push_str("    \"showcase_rows\": [\n");
    for (idx, r) in p1.showcase_rows.iter().enumerate() {
        let comma = if idx + 1 == p1.showcase_rows.len() { "" } else { "," };
        json.push_str(&format!(
            "      {{\"curve_id\": \"{}\", \"bits\": {}, \"n\": {}, \"hnp_verified\": {}, \"hnp_total\": {}, \"hnp_mean_fmul_eq\": {:.2}, \"hnp_mean_wall_us\": {:.2}, \"hnp_max_swaps\": {}, \"rho_verified\": {}, \"rho_total\": {}, \"rho_mean_fmul_eq\": {:.2}, \"rho_mean_wall_us\": {:.2}, \"speedup_fmul_eq\": {:.4}, \"speedup_wall\": {:.4}}}{comma}\n",
            r.curve_id, r.bits, r.n, r.hnp_verified, r.hnp_total, r.hnp_mean_fmul_eq, r.hnp_mean_wall_us, r.hnp_max_swaps, r.rho_verified, r.rho_total, r.rho_mean_fmul_eq, r.rho_mean_wall_us, r.speedup_fmul_eq, r.speedup_wall
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 2
    json.push_str("  \"panel2\": {\n");
    json.push_str(&format!("    \"ipa_total_instances\": {},\n", p2.ipa_total_instances));
    json.push_str(&format!("    \"ipa_total_accepted\": {},\n", p2.ipa_total_accepted));
    json.push_str(&format!("    \"ipa_rewind_total\": {},\n", p2.ipa_rewind_total));
    json.push_str(&format!("    \"ipa_rewind_recovered\": {},\n", p2.ipa_rewind_recovered));
    json.push_str("    \"ipa_rows\": [\n");
    for (idx, r) in p2.ipa_rows.iter().enumerate() {
        let comma = if idx + 1 == p2.ipa_rows.len() { "" } else { "," };
        json.push_str(&format!(
            "      {{\"n_len\": {}, \"rounds\": {}, \"instances\": {}, \"honest_accepted\": {}, \"witness_elements\": {}, \"proof_elements\": {}, \"compression_ratio\": {:.4}, \"final_check_ec_mults\": {}, \"rewind_instances\": {}, \"rewind_recovered\": {}}}{comma}\n",
            r.n_len, r.rounds, r.instances, r.honest_accepted, r.witness_elements, r.proof_elements, r.compression_ratio, r.final_check_ec_mults, r.rewind_instances, r.rewind_recovered
        ));
    }
    json.push_str("    ],\n");
    json.push_str(&format!("    \"sumcheck_prime\": {},\n", p2.sumcheck_prime));
    json.push_str(&format!("    \"sumcheck_honest_total\": {},\n", p2.sumcheck_honest_total));
    json.push_str(&format!("    \"sumcheck_honest_accepted\": {},\n", p2.sumcheck_honest_accepted));
    json.push_str(&format!("    \"sumcheck_cheating_total\": {},\n", p2.sumcheck_cheating_total));
    json.push_str(&format!("    \"sumcheck_cheating_accepted\": {},\n", p2.sumcheck_cheating_accepted));
    json.push_str("    \"sumcheck_rows\": [\n");
    for (idx, r) in p2.sumcheck_rows.iter().enumerate() {
        let comma = if idx + 1 == p2.sumcheck_rows.len() { "" } else { "," };
        json.push_str(&format!(
            "      {{\"num_vars\": {}, \"domain_size\": {}, \"honest_total\": {}, \"honest_accepted\": {}, \"cheating_total\": {}, \"cheating_accepted\": {}, \"mean_prover_ops\": {:.2}, \"mean_verifier_round_ops\": {:.2}, \"asymmetry_ratio\": {:.4}, \"theory_two_pow_v_over_v\": {:.4}}}{comma}\n",
            r.num_vars, r.domain_size, r.honest_total, r.honest_accepted, r.cheating_total, r.cheating_accepted, r.mean_prover_ops, r.mean_verifier_round_ops, r.asymmetry_ratio, r.theory_two_pow_v_over_v
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 3
    json.push_str("  \"panel3\": {\n");
    json.push_str(&format!("    \"real_total\": {},\n", p3.real_total));
    json.push_str(&format!("    \"real_valid\": {},\n", p3.real_valid));
    json.push_str(&format!("    \"sim_total\": {},\n", p3.sim_total));
    json.push_str(&format!("    \"sim_valid\": {},\n", p3.sim_valid));
    json.push_str(&format!("    \"hvzk_auc_rx\": {:.6},\n", p3.hvzk_auc_rx));
    json.push_str(&format!("    \"hvzk_auc_c\": {:.6},\n", p3.hvzk_auc_c));
    json.push_str(&format!("    \"hvzk_auc_s\": {:.6},\n", p3.hvzk_auc_s));
    json.push_str(&format!("    \"hvzk_auc_combined\": {:.6},\n", p3.hvzk_auc_combined));
    json.push_str(&format!("    \"hvzk_auc_worst_dev\": {:.6},\n", p3.hvzk_auc_worst_dev));
    json.push_str(&format!("    \"hvzk_mi_bc_s_ck\": {:.6},\n", p3.hvzk_mi_bc_s_ck));
    json.push_str(&format!("    \"hvzk_mi_bc_rx_k\": {:.6},\n", p3.hvzk_mi_bc_rx_k));
    json.push_str(&format!("    \"hvzk_mi_bc_s_k\": {:.6},\n", p3.hvzk_mi_bc_s_k));
    json.push_str(&format!("    \"leaky_total\": {},\n", p3.leaky_total));
    json.push_str(&format!("    \"leaky_valid\": {},\n", p3.leaky_valid));
    json.push_str(&format!("    \"leaky_mi_bc_s_ck\": {:.6},\n", p3.leaky_mi_bc_s_ck));
    json.push_str(&format!("    \"leaky_auc_residual\": {:.6},\n", p3.leaky_auc_residual));
    json.push_str(&format!("    \"leaky_auc_keyfree_hnp\": {:.6},\n", p3.leaky_auc_keyfree_hnp));
    json.push_str(&format!("    \"leaky_mean_hnp_sv_ratio\": {:.6},\n", p3.leaky_mean_hnp_sv_ratio));
    json.push_str(&format!("    \"sim_mean_hnp_sv_ratio\": {:.6},\n", p3.sim_mean_hnp_sv_ratio));
    json.push_str(&format!("    \"folding_total\": {},\n", p3.folding_total));
    json.push_str(&format!("    \"folding_exact_verified\": {},\n", p3.folding_exact_verified));
    json.push_str(&format!("    \"folding_chi2_df_kfold\": {:.6},\n", p3.folding_chi2_df_kfold));
    json.push_str(&format!("    \"folding_chi2_df_qfold_x\": {:.6},\n", p3.folding_chi2_df_qfold_x));
    json.push_str(&format!("    \"folding_mean_min_dist\": {:.6}\n", p3.folding_mean_min_dist));
    json.push_str("  },\n");

    // Panel 4
    json.push_str("  \"panel4\": {\n");
    json.push_str(&format!("    \"solves_per_arm\": {},\n", p4.solves_per_arm));
    json.push_str(&format!("    \"hnp_verified_total\": {},\n", p4.hnp_verified_total));
    json.push_str(&format!("    \"rho_verified_total\": {},\n", p4.rho_verified_total));
    json.push_str(&format!("    \"schnorr_verified_total\": {},\n", p4.schnorr_verified_total));
    json.push_str(&format!("    \"bp_verified_total\": {},\n", p4.bp_verified_total));
    json.push_str(&format!("    \"hnp_ols_fmul\": {},\n", fmt_ols(&p4.hnp_ols_fmul)));
    json.push_str(&format!("    \"rho_ols_fmul\": {},\n", fmt_ols(&p4.rho_ols_fmul)));
    json.push_str(&format!("    \"rho_ols_steps\": {},\n", fmt_ols(&p4.rho_ols_steps)));
    json.push_str(&format!("    \"schnorr_ols_fmul\": {},\n", fmt_ols(&p4.schnorr_ols_fmul)));
    json.push_str(&format!("    \"schnorr_ols_steps\": {},\n", fmt_ols(&p4.schnorr_ols_steps)));
    json.push_str(&format!("    \"bp_ols_fmul\": {},\n", fmt_ols(&p4.bp_ols_fmul)));
    json.push_str(&format!("    \"bp_ols_steps\": {},\n", fmt_ols(&p4.bp_ols_steps)));
    json.push_str(&format!("    \"rho_wins_vs_schnorr_fmul\": {},\n", p4.rho_wins_vs_schnorr_fmul));
    json.push_str(&format!("    \"rho_wins_vs_bp_fmul\": {},\n", p4.rho_wins_vs_bp_fmul));
    json.push_str(&format!("    \"rho_wins_all_cold_ip_fmul\": {},\n", p4.rho_wins_all_cold_ip_fmul));
    json.push_str(&format!("    \"rho_wins_all_cold_ip_wall\": {},\n", p4.rho_wins_all_cold_ip_wall));
    json.push_str(&format!("    \"min_schnorr_overhead_fmul\": {:.4},\n", p4.min_schnorr_overhead_fmul));
    json.push_str(&format!("    \"mean_schnorr_overhead_fmul\": {:.4},\n", p4.mean_schnorr_overhead_fmul));
    json.push_str(&format!("    \"min_bp_overhead_fmul\": {:.4},\n", p4.min_bp_overhead_fmul));
    json.push_str(&format!("    \"mean_bp_overhead_fmul\": {:.4},\n", p4.mean_bp_overhead_fmul));
    json.push_str("    \"rows\": [\n");
    for (idx, r) in p4.rows.iter().enumerate() {
        let comma = if idx + 1 == p4.rows.len() { "" } else { "," };
        json.push_str(&format!(
            "      {{\"curve_id\": \"{}\", \"bits\": {}, \"n\": {}, \"hnp_fmul_eq\": {:.2}, \"hnp_wall_us\": {:.2}, \"hnp_verified\": {}, \"rho_steps\": {:.2}, \"rho_fmul_eq\": {:.2}, \"rho_wall_us\": {:.2}, \"rho_verified\": {}, \"schnorr_steps\": {:.2}, \"schnorr_fmul_eq\": {:.2}, \"schnorr_wall_us\": {:.2}, \"schnorr_verified\": {}, \"schnorr_ratio_fmul\": {:.4}, \"schnorr_ratio_wall\": {:.4}, \"bp_steps\": {:.2}, \"bp_fmul_eq\": {:.2}, \"bp_wall_us\": {:.2}, \"bp_verified\": {}, \"bp_ratio_fmul\": {:.4}, \"bp_ratio_wall\": {:.4}, \"rho_beats_all_cold_ip_fmul\": {}, \"rho_beats_all_cold_ip_wall\": {}}}{comma}\n",
            r.curve_id, r.bits, r.n, r.hnp_fmul_eq, r.hnp_wall_us, r.hnp_verified, r.rho_steps, r.rho_fmul_eq, r.rho_wall_us, r.rho_verified, r.schnorr_steps, r.schnorr_fmul_eq, r.schnorr_wall_us, r.schnorr_verified, r.schnorr_ratio_fmul, r.schnorr_ratio_wall, r.bp_steps, r.bp_fmul_eq, r.bp_wall_us, r.bp_verified, r.bp_ratio_fmul, r.bp_ratio_wall, r.rho_beats_all_cold_ip_fmul, r.rho_beats_all_cold_ip_wall
        ));
    }
    json.push_str("    ]\n  }\n}\n");

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output directory");
        }
    }
    fs::write(&out_path, json).expect("write measurements JSON");

    println!(
        "Wave 83B completed in {:.3}s | P1: honest={}/{}, rewind={}/{}, reuse={}/{}, show_hnp={}/{} (max {:.2}x) | P2: ipa={}/{}, rewind={}/{}, sc_hon={}/{}, sc_cheat={}/{} | P3: hvzk_auc={:.4}, mi={:.5}b (leaky mi={:.3}b, hnp_auc={:.4}), fold={}/{} | P4: hnp_ols={:.4}, rho_ols={:.4}, sch_ols={:.4}, bp_ols={:.4}, rho_wins_fmul={}/28, rho_wins_wall={}/28",
        elapsed_s,
        p1.honest_passed, p1.honest_total,
        p1.rewind_recovered, p1.rewind_total,
        p1.nonce_reuse_recovered, p1.nonce_reuse_total,
        p1.showcase_hnp_verified, p1.showcase_hnp_total, p1.showcase_max_speedup_fmul,
        p2.ipa_total_accepted, p2.ipa_total_instances,
        p2.ipa_rewind_recovered, p2.ipa_rewind_total,
        p2.sumcheck_honest_accepted, p2.sumcheck_honest_total,
        p2.sumcheck_cheating_accepted, p2.sumcheck_cheating_total,
        p3.hvzk_auc_combined, p3.hvzk_mi_bc_s_ck, p3.leaky_mi_bc_s_ck, p3.leaky_auc_keyfree_hnp,
        p3.folding_exact_verified, p3.folding_total,
        p4.hnp_ols_fmul.slope, p4.rho_ols_fmul.slope, p4.schnorr_ols_fmul.slope, p4.bp_ols_fmul.slope,
        p4.rho_wins_all_cold_ip_fmul, p4.rho_wins_all_cold_ip_wall
    );
}
