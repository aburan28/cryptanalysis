#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use tower_extnfs_calibration::bigint::{
    verify_non_pairing_no_small_embedding, verify_pairing_embedding_degree, BigUint,
};
use tower_extnfs_calibration::extnfs_cost::{
    build_sensitivity_table, evaluate_extnfs_cost, run_poly_selection_ensemble,
    run_published_retrodiction, CostModel, CostQuery, DickmanRho,
};
use tower_extnfs_calibration::f121::run_f121_certified_dlp;
use tower_extnfs_calibration::tower::{run_h_pair_split_census, run_tower_isomorphism_suite};
use tower_extnfs_calibration::toy_tnfs::run_toy_tnfs_calibration;

fn esc(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn fmt_u64_vec(v: &[u64]) -> String {
    let inner: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", inner.join(", "))
}

fn fmt_pair_vec(v: &[(u64, u64)]) -> String {
    let inner: Vec<String> = v.iter().map(|(a, b)| format!("[{a}, {b}]")).collect();
    format!("[{}]", inner.join(", "))
}

struct DeployedSpec {
    curve_id: &'static str,
    is_pairing: bool,
    k: usize,
    eta: usize,
    kappa: usize,
    special_deg_p: usize,
    p_hex: &'static str,
    r_hex: &'static str,
}

fn main() {
    let t0 = Instant::now();
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from("results/measurements.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    // ------------------------------------------------------------------------
    // Panel 1A: H-PAIR-62e9cc / EXP-PAIR-513c28 Split Census, Tower Iso, F_121
    // ------------------------------------------------------------------------
    let degrees = [4u64, 5, 6, 8, 12];
    let split_rows = run_h_pair_split_census(&degrees);
    let split_counts: Vec<usize> = split_rows.iter().map(|r| r.coprime_count).collect();
    let split_enum_all_agree = split_rows.iter().all(|r| r.enumerators_agree);
    let split_tuple_exact = split_counts == vec![0, 0, 2, 0, 2];

    let tower_rows = run_tower_isomorphism_suite(&[5, 7, 11], 2026122511);
    let coprime_towers_total = tower_rows.iter().filter(|r| r.coprime).count();
    let coprime_towers_passed = tower_rows.iter().filter(|r| r.coprime && r.passed).count();
    let prime_power_nulls_total = tower_rows.iter().filter(|r| !r.coprime).count();
    let prime_power_nulls_passed = tower_rows.iter().filter(|r| !r.coprime && r.passed).count();
    let tower_iso_pass_rate = (coprime_towers_passed as f64) / (coprime_towers_total.max(1) as f64);

    let f121 = run_f121_certified_dlp();
    let f121_full_recovery_rate =
        (f121.full_group_verified as f64) / (f121.full_group_total.max(1) as f64);
    let h_pair_62e9cc_pass = split_enum_all_agree && split_tuple_exact && f121.passed;

    // ------------------------------------------------------------------------
    // Panel 1B: Toy GF(p^6) & GF(p^{12}) Tower-NFS Calibration
    // ------------------------------------------------------------------------
    let rho = DickmanRho::new(30.0, 0.005);
    let rho_err_2 = (rho.eval(2.0) - (1.0 - 2.0f64.ln())).abs();
    let rho_err_3 = (rho.eval(3.0) - 0.04860838829113158).abs();
    let rho_err_4 = (rho.eval(4.0) - 0.00491092564776083).abs();

    let toy_rows = run_toy_tnfs_calibration(&[5, 7, 11], &rho);
    let toy_shared_verified = toy_rows.iter().filter(|r| r.shared_irred_verified).count();
    let toy_norm_div_passed: usize = toy_rows.iter().map(|r| r.norm_div_checks_passed).sum();
    let toy_norm_div_total = toy_rows.len() * 4;

    // ------------------------------------------------------------------------
    // Panel 2: Published Record Retrodiction & Memory-Charged Deployed Curves
    // ------------------------------------------------------------------------
    let retro_rows = run_published_retrodiction(&rho);
    let max_abs_retro_bits = retro_rows
        .iter()
        .map(|r| r.abs_residual_bits)
        .fold(0.0f64, f64::max);
    let retro_all_within_band = retro_rows.iter().all(|r| r.within_5b_band);

    let deployed_specs = [
        DeployedSpec {
            curve_id: "BN254",
            is_pairing: true,
            k: 12,
            eta: 3,
            kappa: 4,
            special_deg_p: 4,
            p_hex: "30644e72e131a029b85045b68181585d97816a916871ca8d3c208c16d87cfd47",
            r_hex: "30644e72e131a029b85045b68181585d2833e84879b9709143e1f593f0000001",
        },
        DeployedSpec {
            curve_id: "BLS12-381",
            is_pairing: true,
            k: 12,
            eta: 3,
            kappa: 4,
            special_deg_p: 6,
            p_hex: "1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaaab",
            r_hex: "73eda753299d7d483339d80809a1d80553bda402fffe5bfeffffffff00000001",
        },
        DeployedSpec {
            curve_id: "BW6-761",
            is_pairing: true,
            k: 6,
            eta: 2,
            kappa: 3,
            special_deg_p: 12,
            p_hex: "122e824fb83ce0ad187c94004faff3eb926186a81d14688528275ef8087be41707ba638e584e91903cebaff25b423048689c8ed12f9fd9071dcd3dc73ebff2e98a116c25667a8f8160cf8aeeaf0a437e6913e6870000082f49d00000000008b",
            r_hex: "01ae3a4617c510eac63b05c06ca1493b1a22d9f300f5138f1ef3622fba094800170b5d44300000008508c00000000001",
        },
        DeployedSpec {
            curve_id: "MNT6-753",
            is_pairing: true,
            k: 6,
            eta: 2,
            kappa: 3,
            special_deg_p: 2,
            p_hex: "01c4c62d92c41110229022eee2cdadb7f997505b8fafed5eb7e8f96c97d87307fdb925e8a0ed8d99d124d9a15af79db26c5c28c859a99b3eebca9429212636b9dff97634993aa4d6c381bc3f0057974ea099170fa13a4fd90776e240000001",
            r_hex: "01c4c62d92c41110229022eee2cdadb7f997505b8fafed5eb7e8f96c97d87307fdb925e8a0ed8d99d124d9a15af79db117e776f218059db80f0da5cb537e38685acce9767254a4638810719ac425f0e39d54522cdd119f5e9063de245e8001",
        },
        DeployedSpec {
            curve_id: "secp256k1",
            is_pairing: false,
            k: 0,
            eta: 0,
            kappa: 0,
            special_deg_p: 0,
            p_hex: "fffffffffffffffffffffffffffffffffffffffffffffffffffffffefffffc2f",
            r_hex: "fffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141",
        },
        DeployedSpec {
            curve_id: "P-256",
            is_pairing: false,
            k: 0,
            eta: 0,
            kappa: 0,
            special_deg_p: 0,
            p_hex: "ffffffff00000001000000000000000000000000ffffffffffffffffffffffff",
            r_hex: "ffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551",
        },
    ];

    let mut deployed_json = Vec::new();
    let mut pairing_all_verified = true;
    let mut non_pairing_controls_pass = true;
    let mut mem_monotone_ok = true;
    let mut bls12_381_mesh_bits = 0.0f64;
    let mut bn254_q_saved: Option<CostQuery> = None;
    let mut bls_q_saved: Option<CostQuery> = None;
    let mut bn254_ens_saved = None;
    let mut bls_ens_saved = None;

    for (idx, sp) in deployed_specs.iter().enumerate() {
        let p_big = BigUint::from_hex(sp.p_hex);
        let r_big = BigUint::from_hex(sp.r_hex);
        let p_bits = p_big.bit_len();
        let r_bits = r_big.bit_len();
        let rho_bits = 0.5 * r_big.to_f64_log2();

        if !sp.is_pairing {
            let (primes_ok, no_small_k) = verify_non_pairing_no_small_embedding(&p_big, &r_big, 1024);
            let ok = primes_ok && no_small_k;
            if !ok {
                non_pairing_controls_pass = false;
            }
            deployed_json.push(format!(
                concat!(
                    "    {{\n",
                    "      \"curve_id\": \"{}\",\n",
                    "      \"is_pairing\": false,\n",
                    "      \"p_bits\": {},\n",
                    "      \"r_bits\": {},\n",
                    "      \"cold_pollard_rho_bits\": {:.4},\n",
                    "      \"primes_mr40_verified\": {},\n",
                    "      \"no_embedding_degree_le_1024\": {},\n",
                    "      \"extnfs_status\": \"inapplicable_non_pairing\"\n",
                    "    }}"
                ),
                sp.curve_id, p_bits, r_bits, rho_bits, primes_ok, no_small_k
            ));
            continue;
        }

        let (primes_ok, pk_min, phi_ok) = verify_pairing_embedding_degree(&p_big, &r_big, sp.k as u64);
        if !(primes_ok && pk_min && phi_ok) {
            pairing_all_verified = false;
        }
        let q_bits = ((sp.k as f64) * p_big.to_f64_log2()).round() as usize;

        let base_q = CostQuery {
            p_bits: p_big.to_f64_log2(),
            k: sp.k,
            eta: sp.eta,
            kappa: sp.kappa,
            r_bits: r_big.to_f64_log2(),
            method: "SexTNFS".to_string(),
            special_deg_p: sp.special_deg_p,
            galois_sieve: 6,
            galois_la: 2,
            alpha_bits: 0.0,
            allow_swap: true,
            include_descent: true,
            filter_shift_bits: 2.0,
            row_weight: 100.0,
            sieve_const_bits: 2.0,
        };

        let seed_c = 2026122513u64.wrapping_add((idx as u64) * 1009);
        let e0 = run_poly_selection_ensemble(&rho, &base_q, CostModel::OpsOnly, 64, seed_c);
        let e1 = run_poly_selection_ensemble(&rho, &base_q, CostModel::MeshSqrtM, 64, seed_c);
        let e2 = run_poly_selection_ensemble(&rho, &base_q, CostModel::AreaTimeFullM, 64, seed_c);
        if !(e0.median_bits < e1.median_bits && e1.median_bits < e2.median_bits) {
            mem_monotone_ok = false;
        }

        // Also evaluate Conjugation-exTNFS and GJL-exTNFS under M0 and M1
        let mut q_conj = base_q.clone();
        q_conj.method = "Conjugation".to_string();
        let c_conj_m0 = evaluate_extnfs_cost(&rho, &q_conj, CostModel::OpsOnly);
        let c_conj_m1 = evaluate_extnfs_cost(&rho, &q_conj, CostModel::MeshSqrtM);

        let mut q_gjl = base_q.clone();
        q_gjl.method = "GJL".to_string();
        let c_gjl_m0 = evaluate_extnfs_cost(&rho, &q_gjl, CostModel::OpsOnly);

        if sp.curve_id == "BN254" {
            bn254_q_saved = Some(base_q.clone());
            bn254_ens_saved = Some(e0.clone());
        } else if sp.curve_id == "BLS12-381" {
            bls12_381_mesh_bits = e1.median_bits;
            bls_q_saved = Some(base_q.clone());
            bls_ens_saved = Some(e0.clone());
        }

        deployed_json.push(format!(
            concat!(
                "    {{\n",
                "      \"curve_id\": \"{}\",\n",
                "      \"is_pairing\": true,\n",
                "      \"k\": {},\n",
                "      \"eta\": {},\n",
                "      \"kappa\": {},\n",
                "      \"special_deg_p\": {},\n",
                "      \"p_bits\": {},\n",
                "      \"r_bits\": {},\n",
                "      \"q_bits\": {},\n",
                "      \"cold_pollard_rho_bits\": {:.4},\n",
                "      \"primes_mr40_verified\": {},\n",
                "      \"embedding_degree_exact\": {},\n",
                "      \"cyclotomic_phi_k_divides_verified\": {},\n",
                "      \"sextnfs_m0_ops\": {{\"p10\": {:.4}, \"median\": {:.4}, \"p90\": {:.4}, \"spread\": {:.4}, \"log2_ram_tib\": {:.4}, \"log2_b\": {:.2}, \"log2_nmat\": {:.2}}},\n",
                "      \"sextnfs_m1_mesh\": {{\"p10\": {:.4}, \"median\": {:.4}, \"p90\": {:.4}, \"spread\": {:.4}, \"log2_ram_tib\": {:.4}, \"log2_b\": {:.2}, \"log2_nmat\": {:.2}}},\n",
                "      \"sextnfs_m2_at\": {{\"p10\": {:.4}, \"median\": {:.4}, \"p90\": {:.4}, \"spread\": {:.4}, \"log2_ram_tib\": {:.4}, \"log2_b\": {:.2}, \"log2_nmat\": {:.2}}},\n",
                "      \"conj_extnfs_m0_bits\": {:.4},\n",
                "      \"conj_extnfs_m1_bits\": {:.4},\n",
                "      \"gjl_extnfs_m0_bits\": {:.4}\n",
                "    }}"
            ),
            sp.curve_id,
            sp.k,
            sp.eta,
            sp.kappa,
            sp.special_deg_p,
            p_bits,
            r_bits,
            q_bits,
            rho_bits,
            primes_ok,
            pk_min,
            phi_ok,
            e0.p10_bits,
            e0.median_bits,
            e0.p90_bits,
            e0.spread_p90_m_p10,
            e0.median_log2_ram_tib,
            e0.median_log2_b,
            e0.median_log2_nmat,
            e1.p10_bits,
            e1.median_bits,
            e1.p90_bits,
            e1.spread_p90_m_p10,
            e1.median_log2_ram_tib,
            e1.median_log2_b,
            e1.median_log2_nmat,
            e2.p10_bits,
            e2.median_bits,
            e2.p90_bits,
            e2.spread_p90_m_p10,
            e2.median_log2_ram_tib,
            e2.median_log2_b,
            e2.median_log2_nmat,
            c_conj_m0.log2_total_cost,
            c_conj_m1.log2_total_cost,
            c_gjl_m0.log2_total_cost
        ));
    }

    let sensitivity_rows = build_sensitivity_table(
        &rho,
        bn254_q_saved.as_ref().unwrap(),
        bls_q_saved.as_ref().unwrap(),
        bn254_ens_saved.as_ref().unwrap(),
        bls_ens_saved.as_ref().unwrap(),
    );

    let falsifier_triggered = !h_pair_62e9cc_pass
        || tower_iso_pass_rate < 1.0
        || prime_power_nulls_passed != prime_power_nulls_total
        || f121_full_recovery_rate < 1.0
        || toy_shared_verified != toy_rows.len()
        || toy_norm_div_passed != toy_norm_div_total
        || !retro_all_within_band
        || !pairing_all_verified
        || !non_pairing_controls_pass
        || !mem_monotone_ok;

    let elapsed_s = t0.elapsed().as_secs_f64();

    // Serialize structured JSON
    let split_json: Vec<String> = split_rows
        .iter()
        .map(|r| {
            format!(
                "      {{\"n\": {}, \"coprime_count\": {}, \"uniform_composite_count\": {}, \"enumerators_agree\": {}, \"pairs\": {}}}",
                r.n,
                r.coprime_count,
                r.uniform_composite_count,
                r.enumerators_agree,
                fmt_pair_vec(&r.enum1_pairs)
            )
        })
        .collect();

    let tower_json: Vec<String> = tower_rows
        .iter()
        .map(|r| {
            format!(
                "    {{\"p\": {}, \"n\": {}, \"eta\": {}, \"kappa\": {}, \"coprime\": {}, \"h_coeffs\": {}, \"f_coeffs\": {}, \"h_irr_fp\": {}, \"f_irr_fp\": {}, \"f_irr_over_fp_eta\": {}, \"iso_samples\": {}, \"iso_add_ok\": {}, \"iso_mul_ok\": {}, \"frob_ok\": {}, \"rel_norm_ok\": {}, \"abs_norm_ok\": {}, \"passed\": {}}}",
                r.p, r.n, r.eta, r.kappa, r.coprime, fmt_u64_vec(&r.h_coeffs), fmt_u64_vec(&r.f_coeffs),
                r.h_irreducible_fp, r.f_irreducible_fp, r.f_irreducible_over_fp_eta,
                r.iso_samples, r.iso_add_verified, r.iso_mul_verified,
                r.frobenius_verified, r.rel_norm_verified, r.abs_norm_verified, r.passed
            )
        })
        .collect();

    let toy_json: Vec<String> = toy_rows
        .iter()
        .map(|r| {
            format!(
                "    {{\"p\": {}, \"n\": {}, \"eta\": {}, \"kappa\": {}, \"method\": \"{}\", \"deg_f0\": {}, \"deg_f1\": {}, \"max_c0\": {}, \"max_c1\": {}, \"shared_irred_verified\": {}, \"pairs\": {}, \"norm_div_ok\": {}, \"mean_log2_n0\": {:.4}, \"mean_log2_n1\": {:.4}, \"sm13\": {}, \"sm19\": {}, \"sm29\": {}, \"sm41\": {}, \"emp_rate_b29\": {:.6}, \"dickman_rate_b29\": {:.6}}}",
                r.p, r.n, r.eta, r.kappa, esc(&r.method), r.deg_f0, r.deg_f1,
                r.max_coeff_f0, r.max_coeff_f1, r.shared_irred_verified, r.pairs_enumerated,
                r.norm_div_checks_passed, r.mean_log2_n0, r.mean_log2_n1,
                r.smooth_b13, r.smooth_b19, r.smooth_b29, r.smooth_b41,
                r.empirical_rate_b29, r.dickman_pred_rate_b29
            )
        })
        .collect();

    let retro_json: Vec<String> = retro_rows
        .iter()
        .map(|r| {
            format!(
                "    {{\"id\": \"{}\", \"citation\": \"{}\", \"k\": {}, \"eta\": {}, \"kappa\": {}, \"q_bits\": {}, \"method\": \"{}\", \"published_log2_ops\": {:.4}, \"predicted_log2_ops\": {:.4}, \"residual_bits\": {:.4}, \"abs_residual_bits\": {:.4}, \"within_5b_band\": {}, \"log2_peak_ram_tib\": {:.4}, \"opt_log2_b\": {:.2}}}",
                esc(&r.id), esc(&r.citation), r.k, r.eta, r.kappa, r.q_bits, esc(&r.method),
                r.published_log2_ops, r.predicted_log2_ops, r.residual_bits, r.abs_residual_bits,
                r.within_5b_band, r.log2_peak_ram_tib, r.opt_log2_b
            )
        })
        .collect();

    let sens_json: Vec<String> = sensitivity_rows
        .iter()
        .map(|r| {
            format!(
                "    {{\"lever\": \"{}\", \"low_setting\": \"{}\", \"high_setting\": \"{}\", \"bn254_swing_bits\": {:.4}, \"bls12_381_swing_bits\": {:.4}, \"max_swing_bits\": {:.4}}}",
                esc(&r.lever), esc(&r.low_setting), esc(&r.high_setting),
                r.bn254_swing_bits, r.bls12_381_swing_bits, r.max_swing_bits
            )
        })
        .collect();

    let full_json = format!(
        concat!(
            "{{\n",
            "  \"experiment\": \"TOWER-EXTNFS-CALIBRATION-20261225\",\n",
            "  \"atlas_leads\": [\"LEAD-TRF-pairing-target-field-recost\"],\n",
            "  \"ledger_refs\": [\"RQ-PAIR-f2e31f\", \"H-PAIR-62e9cc\", \"EXP-PAIR-513c28\", \"GOAL-PAIR-001\"],\n",
            "  \"elapsed_s\": {:.4},\n",
            "  \"falsifier_triggered\": {},\n",
            "  \"h_pair_62e9cc_pass\": {},\n",
            "  \"panel1_tower_iso_pass_rate\": {:.6},\n",
            "  \"panel1_coprime_towers_passed\": {},\n",
            "  \"panel1_coprime_towers_total\": {},\n",
            "  \"panel1_prime_power_nulls_passed\": {},\n",
            "  \"panel1_prime_power_nulls_total\": {},\n",
            "  \"panel1_f121_full_recovery_rate\": {:.6},\n",
            "  \"panel1_toy_tnfs_cells\": {},\n",
            "  \"panel1_toy_tnfs_shared_verified\": {},\n",
            "  \"panel1_toy_tnfs_norm_div_passed\": {},\n",
            "  \"panel1_toy_tnfs_norm_div_total\": {},\n",
            "  \"dickman_rho_validation\": {{\"err_u2\": {:.3e}, \"err_u3\": {:.3e}, \"err_u4\": {:.3e}}},\n",
            "  \"panel2_retrodiction_all_within_band\": {},\n",
            "  \"panel2_max_retrodiction_abs_residual_bits\": {:.4},\n",
            "  \"panel2_pairing_curves_verified\": {},\n",
            "  \"panel2_non_pairing_controls_pass\": {},\n",
            "  \"panel2_memory_monotone_ok\": {},\n",
            "  \"panel2_bls12_381_mesh_bits\": {:.4},\n",
            "  \"h_pair_62e9cc_split_census\": {{\n",
            "    \"predicted_tuple\": [0, 0, 2, 0, 2],\n",
            "    \"measured_tuple\": {:?},\n",
            "    \"enumerators_agree\": {},\n",
            "    \"tuple_exact_match\": {},\n",
            "    \"rows\": [\n{}\n    ]\n",
            "  }},\n",
            "  \"f121_certification\": {{\n",
            "    \"modulus\": \"z^2 + 1 over F_11\",\n",
            "    \"modulus_irreducible\": {},\n",
            "    \"squares_mod_11\": {},\n",
            "    \"generator\": \"{}+{}z\",\n",
            "    \"generator_a\": {},\n",
            "    \"generator_b\": {},\n",
            "    \"generator_order_120_verified\": {},\n",
            "    \"g_pow_12\": \"{}+{}z\",\n",
            "    \"target\": \"{}+{}z\",\n",
            "    \"s_bsgs\": {},\n",
            "    \"t_bsgs\": {},\n",
            "    \"s_ic\": {},\n",
            "    \"bsgs_ic_agree\": {},\n",
            "    \"power_rtl_ok\": {},\n",
            "    \"power_ltr_ok\": {},\n",
            "    \"subfield_identity_s_eq_12t\": {},\n",
            "    \"ic_factor_base_size\": {},\n",
            "    \"ic_relations_collected\": {},\n",
            "    \"ic_factor_base_logs_verified\": {},\n",
            "    \"subgroup_r5_verified\": {},\n",
            "    \"subgroup_r5_total\": {},\n",
            "    \"full_group_verified\": {},\n",
            "    \"full_group_total\": {},\n",
            "    \"passed\": {}\n",
            "  }},\n",
            "  \"panel1_tower_certifications\": [\n{}\n  ],\n",
            "  \"panel1_toy_tnfs_rows\": [\n{}\n  ],\n",
            "  \"panel2_retrodiction_rows\": [\n{}\n  ],\n",
            "  \"panel2_deployed_curves\": [\n{}\n  ],\n",
            "  \"panel2_sensitivity_table\": [\n{}\n  ]\n",
            "}}\n"
        ),
        elapsed_s,
        falsifier_triggered,
        h_pair_62e9cc_pass,
        tower_iso_pass_rate,
        coprime_towers_passed,
        coprime_towers_total,
        prime_power_nulls_passed,
        prime_power_nulls_total,
        f121_full_recovery_rate,
        toy_rows.len(),
        toy_shared_verified,
        toy_norm_div_passed,
        toy_norm_div_total,
        rho_err_2,
        rho_err_3,
        rho_err_4,
        retro_all_within_band,
        max_abs_retro_bits,
        pairing_all_verified,
        non_pairing_controls_pass,
        mem_monotone_ok,
        bls12_381_mesh_bits,
        split_counts,
        split_enum_all_agree,
        split_tuple_exact,
        split_json.join(",\n"),
        f121.modulus_irreducible,
        fmt_u64_vec(&f121.squares_mod_11),
        f121.generator_a,
        f121.generator_b,
        f121.generator_a,
        f121.generator_b,
        f121.generator_order_120_verified,
        f121.g_pow_12_a,
        f121.g_pow_12_b,
        f121.target_a,
        f121.target_b,
        f121.s_bsgs,
        f121.t_bsgs,
        f121.s_ic,
        f121.bsgs_ic_agree,
        f121.power_rtl_ok,
        f121.power_ltr_ok,
        f121.subfield_identity_s_eq_12t,
        f121.ic_factor_base_size,
        f121.ic_relations_collected,
        f121.ic_factor_base_logs_verified,
        f121.subgroup_r5_verified,
        f121.subgroup_r5_total,
        f121.full_group_verified,
        f121.full_group_total,
        f121.passed,
        tower_json.join(",\n"),
        toy_json.join(",\n"),
        retro_json.join(",\n"),
        deployed_json.join(",\n"),
        sens_json.join(",\n")
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    fs::write(&out_path, full_json).expect("write measurements.json");
    println!(
        "TOWER-EXTNFS-CALIBRATION-20261225 complete in {:.3}s | falsifier_triggered={} | H-PAIR-62e9cc={} | F121={}/{} | towers={}/{} | max_retro_err={:.2}b | BLS12-381_M1={:.2}b",
        elapsed_s,
        falsifier_triggered,
        h_pair_62e9cc_pass,
        f121.full_group_verified,
        f121.full_group_total,
        coprime_towers_passed,
        coprime_towers_total,
        max_abs_retro_bits,
        bls12_381_mesh_bits
    );
}
