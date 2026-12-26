#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_valiant_ec_wall::panel1::run_panel1;
use prime_valiant_ec_wall::panel2::run_panel2;
use prime_valiant_ec_wall::panel3a::run_panel3a;
use prime_valiant_ec_wall::panel3b::run_panel3b;
use prime_valiant_ec_wall::panel4::run_panel4;
use prime_valiant_ec_wall::stats::OlsFit;

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{}\":", key);
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = json[pos + needle.len()..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("bad u64 for {key}: {e}"))
}

fn extract_u32_array(json: &str, key: &str, after: &str) -> Vec<u32> {
    let base = json
        .find(after)
        .unwrap_or_else(|| panic!("missing section {after}"));
    let slice = &json[base..];
    let needle = format!("\"{}\":", key);
    let pos = slice
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array {key} after {after}"));
    let rest = &slice[pos + needle.len()..];
    let lbr = rest.find('[').expect("missing [");
    let rbr = rest[lbr + 1..].find(']').expect("missing ]");
    rest[lbr + 1..lbr + 1 + rbr]
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("bad array u32"))
            }
        })
        .collect()
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}}",
        o.slope, o.intercept, o.r2, o.se_slope, o.ci95_lo, o.ci95_hi
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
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

    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let seed_p1_fp = extract_u64(&seeds_text, "panel1_matrix_fp");
    let seed_p1_f2 = extract_u64(&seeds_text, "panel1_matrix_f2");
    let seed_p2_curves = extract_u64(&seeds_text, "panel2_curves_24");
    let seed_p2_scalars = extract_u64(&seeds_text, "panel2_slp_scalars");
    let seed_p2_mobius = extract_u64(&seeds_text, "panel2_mobius_ctrl");
    let seed_p3a_curves = extract_u64(&seeds_text, "panel3a_small_curves");
    let seed_p3b_curves = extract_u64(&seeds_text, "panel3b_cold_curves");
    let seed_p3b_targets = extract_u64(&seeds_text, "panel3b_cold_targets");
    let seed_p4_walks = extract_u64(&seeds_text, "panel4_rho_walks");

    let p1_prime = extract_u64(&seeds_text, "prime_p");
    let p1_dims: Vec<usize> = extract_u32_array(&seeds_text, "dims", "\"panel1_params\"")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let p2_bits = extract_u32_array(&seeds_text, "curve_bits", "\"panel2_params\"");
    let p2_scalars = extract_u64(&seeds_text, "scalars_per_curve") as usize;
    let p2_mobius_trials = extract_u64(&seeds_text, "mobius_trials_per_prime") as usize;
    let p3a_p_min = extract_u64(&seeds_text, "p_min");
    let p3a_p_max = extract_u64(&seeds_text, "p_max");
    let p3a_num_curves = extract_u64(&seeds_text, "num_curves") as usize;
    let p3a_max_k = extract_u64(&seeds_text, "div_poly_max_k") as usize;
    let p3b_bits = extract_u32_array(&seeds_text, "curve_bits", "\"panel3b_params\"");
    let p3b_targets = extract_u64(&seeds_text, "cold_targets_per_curve") as usize;
    let p3b_mi_bins = extract_u64(&seeds_text, "mi_bins") as usize;
    let p4_targs_per_curve = extract_u64(&seeds_text, "rho_targets_per_curve") as usize;

    let t_total = Instant::now();

    let t1 = Instant::now();
    let p1 = run_panel1(p1_prime, &p1_dims, seed_p1_fp, seed_p1_f2);
    let p1_s = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let (p2, _p2_curves) = run_panel2(
        &p2_bits,
        p2_scalars,
        p2_mobius_trials,
        seed_p2_curves,
        seed_p2_scalars,
        seed_p2_mobius,
    );
    let p2_s = t2.elapsed().as_secs_f64();

    let t3a = Instant::now();
    let p3a = run_panel3a(p3a_p_min, p3a_p_max, p3a_num_curves, p3a_max_k, seed_p3a_curves);
    let p3a_s = t3a.elapsed().as_secs_f64();

    let t3b = Instant::now();
    let (p3b, cold_curves, p4_targets) = run_panel3b(
        &p3b_bits,
        p3b_targets,
        p3b_mi_bins,
        seed_p3b_curves,
        seed_p3b_targets,
        p4_targs_per_curve,
    );
    let p3b_s = t3b.elapsed().as_secs_f64();

    let t4 = Instant::now();
    let p4 = run_panel4(&cold_curves, &p4_targets, seed_p4_walks);
    let p4_s = t4.elapsed().as_secs_f64();

    let elapsed_s = t_total.elapsed().as_secs_f64();

    // Check falsifier condition
    let high_z_curves = p3b
        .rows
        .iter()
        .filter(|r| r.predictors.iter().any(|pm| pm.z_msb.abs() >= 3.5))
        .count();
    let falsifier_triggered = p3a.curves_low_rank_hankel > 0
        || p3a.curves_full_interp_deg_ge_m_minus_2 < p3a.curves_count
        || p3b.total_panel4_probe_solves > 0
        || p4.total_mobius_ec_solves > 0
        || high_z_curves >= 3;

    // Emit clean JSON
    let mut j = String::with_capacity(65536);
    j.push_str("{\n");
    j.push_str("  \"experiment\": \"PRIME-VALIANT-ALGEBRAIC-CIRCUIT-DET-PERM-FORWARD-INVERSE-EC-20261225\",\n");
    j.push_str("  \"experiment_id\": \"EXP-PVAL-001\",\n");
    j.push_str("  \"wave\": \"99D\",\n");
    j.push_str(&format!("  \"elapsed_s\": {:.6},\n", elapsed_s));
    j.push_str(&format!(
        "  \"panel_timings_s\": {{\"panel1\": {:.6}, \"panel2\": {:.6}, \"panel3a\": {:.6}, \"panel3b\": {:.6}, \"panel4\": {:.6}}},\n",
        p1_s, p2_s, p3a_s, p3b_s, p4_s
    ));
    j.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));
    j.push_str(&format!(
        "  \"verdict\": \"{}\",\n",
        if falsifier_triggered {
            "FALSIFIER_TRIGGERED"
        } else {
            "CLOSED_OBSTRUCTED_VALIANT_CIRCUIT_WALL"
        }
    ));

    // Panel 1
    j.push_str("  \"panel1\": {\n");
    j.push_str(&format!("    \"prime_p\": {},\n", p1.prime_p));
    j.push_str(&format!("    \"total_f2_trials\": {},\n", p1.total_f2_trials));
    j.push_str(&format!("    \"total_f2_matches\": {},\n", p1.total_f2_matches));
    j.push_str(&format!("    \"all_jn_ok\": {},\n", p1.all_jn_ok));
    j.push_str(&format!("    \"all_diag_ok\": {},\n", p1.all_diag_ok));
    j.push_str(&format!("    \"all_direct_match\": {},\n", p1.all_direct_match));
    j.push_str(&format!("    \"det_poly_ols_log_n\": {},\n", fmt_ols(&p1.det_poly_ols_log_n)));
    j.push_str(&format!("    \"perm_exp_ols_core_n\": {},\n", fmt_ols(&p1.perm_exp_ols_core_n)));
    j.push_str(&format!("    \"perm_exp_ols_all_n\": {},\n", fmt_ols(&p1.perm_exp_ols_all_n)));
    j.push_str(&format!("    \"perm_exp_ols_tail_n\": {},\n", fmt_ols(&p1.perm_exp_ols_tail_n)));
    j.push_str(&format!("    \"ratio_n14_gray_fmul\": {:.4},\n", p1.ratio_n14_gray_fmul));
    j.push_str(&format!("    \"ratio_n14_direct_ops\": {:.4},\n", p1.ratio_n14_direct_ops));
    j.push_str(&format!("    \"ratio_n18_gray_fmul\": {:.4},\n", p1.ratio_n18_gray_fmul));
    j.push_str("    \"rows\": [\n");
    for (idx, r) in p1.rows.iter().enumerate() {
        let comma = if idx + 1 == p1.rows.len() { "" } else { "," };
        j.push_str(&format!(
            "      {{\"n\":{},\"jn_det\":{},\"jn_perm\":{},\"n_factorial_mod_p\":{},\"jn_identity_ok\":{},\"diag_identity_ok\":{},\"f2_trials\":{},\"f2_matches\":{},\"direct_ryser_checked\":{},\"direct_ryser_match\":{},\"direct_ryser_ops\":{},\"det_mean_fmul\":{:.2},\"det_mean_total_ops\":{:.2},\"det_mean_us\":{:.2},\"perm_mean_fmul\":{:.2},\"perm_mean_total_ops\":{:.2},\"perm_mean_us\":{:.2},\"perm_over_det_fmul_ratio\":{:.4},\"perm_over_det_ops_ratio\":{:.4},\"direct_over_det_ops_ratio\":{:.4}}}{}\n",
            r.n, r.jn_det, r.jn_perm, r.n_factorial_mod_p, r.jn_identity_ok, r.diag_identity_ok,
            r.f2_trials, r.f2_matches, r.direct_ryser_checked, r.direct_ryser_match, r.direct_ryser_ops,
            r.det_mean_fmul, r.det_mean_total_ops, r.det_mean_us,
            r.perm_mean_fmul, r.perm_mean_total_ops, r.perm_mean_us,
            r.perm_over_det_fmul_ratio, r.perm_over_det_ops_ratio, r.direct_over_det_ops_ratio, comma
        ));
    }
    j.push_str("    ]\n  },\n");

    // Panel 2
    j.push_str("  \"panel2\": {\n");
    j.push_str(&format!("    \"curves_count\": {},\n", p2.curves_count));
    j.push_str(&format!("    \"total_slp_trials\": {},\n", p2.total_slp_trials));
    j.push_str(&format!("    \"total_slp_matches\": {},\n", p2.total_slp_matches));
    j.push_str(&format!("    \"total_mobius_trials\": {},\n", p2.total_mobius_trials));
    j.push_str(&format!("    \"total_mobius_recovered\": {},\n", p2.total_mobius_recovered));
    j.push_str(&format!("    \"total_mobius_jacobian_exact\": {},\n", p2.total_mobius_jacobian_exact));
    j.push_str(&format!("    \"total_additive_trials\": {},\n", p2.total_additive_trials));
    j.push_str(&format!("    \"total_additive_recovered\": {},\n", p2.total_additive_recovered));
    j.push_str(&format!("    \"daa_ols\": {},\n", fmt_ols(&p2.daa_ols)));
    j.push_str(&format!("    \"mont_ols\": {},\n", fmt_ols(&p2.mont_ols)));
    j.push_str(&format!("    \"mobius_inv_ols\": {},\n", fmt_ols(&p2.mobius_inv_ols)));
    j.push_str(&format!("    \"additive_inv_ols\": {},\n", fmt_ols(&p2.additive_inv_ols)));
    j.push_str("    \"rows\": [\n");
    for (idx, r) in p2.rows.iter().enumerate() {
        let comma = if idx + 1 == p2.rows.len() { "" } else { "," };
        j.push_str(&format!(
            "      {{\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"log2_order\":{:.4},\"slp_trials\":{},\"slp_exact_matches\":{},\"daa_mean_ops30\":{:.2},\"daa_mean_steps\":{:.2},\"mont_mean_ops30\":{:.2},\"mont_mean_steps\":{:.2},\"mobius_trials\":{},\"mobius_recovered\":{},\"mobius_jacobian_exact\":{},\"mobius_inv_mean_ops30\":{:.2},\"additive_trials\":{},\"additive_recovered\":{},\"additive_inv_mean_ops30\":{:.2}}}{}\n",
            r.bits, r.p, r.a, r.b, r.order, r.log2_order, r.slp_trials, r.slp_exact_matches,
            r.daa_mean_ops30, r.daa_mean_steps, r.mont_mean_ops30, r.mont_mean_steps,
            r.mobius_trials, r.mobius_recovered, r.mobius_jacobian_exact, r.mobius_inv_mean_ops30,
            r.additive_trials, r.additive_recovered, r.additive_inv_mean_ops30, comma
        ));
    }
    j.push_str("    ]\n  },\n");

    // Panel 3A
    j.push_str("  \"panel3a\": {\n");
    j.push_str(&format!("    \"curves_count\": {},\n", p3a.curves_count));
    j.push_str(&format!("    \"total_div_poly_pairs\": {},\n", p3a.total_div_poly_pairs));
    j.push_str(&format!("    \"total_div_poly_deg_exact\": {},\n", p3a.total_div_poly_deg_exact));
    j.push_str(&format!("    \"total_div_poly_gcd_one\": {},\n", p3a.total_div_poly_gcd_one));
    j.push_str(&format!("    \"total_div_poly_eval_exact\": {},\n", p3a.total_div_poly_eval_exact));
    j.push_str(&format!("    \"curves_full_interp_deg_ge_m_minus_2\": {},\n", p3a.curves_full_interp_deg_ge_m_minus_2));
    j.push_str(&format!("    \"curves_low_rank_hankel\": {},\n", p3a.curves_low_rank_hankel));
    j.push_str(&format!("    \"curves_full_rank_hankel_inv\": {},\n", p3a.curves_full_rank_hankel_inv));
    j.push_str(&format!("    \"curves_full_rank_hankel_seq\": {},\n", p3a.curves_full_rank_hankel_seq));
    j.push_str(&format!("    \"min_hankel_inv_ratio\": {:.6},\n", p3a.min_hankel_inv_ratio));
    j.push_str(&format!("    \"min_hankel_seq_ratio\": {:.6},\n", p3a.min_hankel_seq_ratio));
    j.push_str(&format!("    \"max_ctrl_hankel_rank\": {},\n", p3a.max_ctrl_hankel_rank));
    j.push_str(&format!("    \"interp_deg_ols\": {},\n", fmt_ols(&p3a.interp_deg_ols)));
    j.push_str("    \"rows\": [\n");
    for (idx, r) in p3a.rows.iter().enumerate() {
        let comma = if idx + 1 == p3a.rows.len() { "" } else { "," };
        let ldegs: Vec<String> = r.lattes_doubling_degs.iter().map(|d| d.to_string()).collect();
        j.push_str(&format!(
            "      {{\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"m_distinct_x\":{},\"div_poly_pairs\":{},\"div_poly_deg_exact\":{},\"div_poly_gcd_one\":{},\"div_poly_eval_exact\":{},\"lattes_doubling_degs\":[{}],\"interp_exact_points\":{},\"interp_degree\":{},\"interp_deg_ratio\":{:.6},\"hankel_dim\":{},\"hankel_inv_rank\":{},\"hankel_seq_rank\":{},\"hankel_linear_ctrl_rank\":{}}}{}\n",
            r.p, r.a, r.b, r.order, r.m_distinct_x, r.div_poly_pairs, r.div_poly_deg_exact,
            r.div_poly_gcd_one, r.div_poly_eval_exact, ldegs.join(","), r.interp_exact_points,
            r.interp_degree, r.interp_deg_ratio, r.hankel_dim, r.hankel_inv_rank,
            r.hankel_seq_rank, r.hankel_linear_ctrl_rank, comma
        ));
    }
    j.push_str("    ]\n  },\n");

    // Panel 3B
    j.push_str("  \"panel3b\": {\n");
    j.push_str(&format!("    \"curves_count\": {},\n", p3b.curves_count));
    j.push_str(&format!("    \"total_cold_targets\": {},\n", p3b.total_cold_targets));
    j.push_str(&format!("    \"total_quad_ctrl_curves_perfect\": {},\n", p3b.total_quad_ctrl_curves_perfect));
    j.push_str(&format!("    \"total_heldout_solves_all_predictors\": {},\n", p3b.total_heldout_solves_all_predictors));
    j.push_str(&format!("    \"total_panel4_probe_solves\": {},\n", p3b.total_panel4_probe_solves));
    j.push_str(&format!("    \"overall_mean_auc\": {:.6},\n", p3b.overall_mean_auc));
    j.push_str(&format!("    \"overall_mean_mi_bc\": {:.6},\n", p3b.overall_mean_mi_bc));
    j.push_str(&format!("    \"overall_max_abs_z\": {:.4},\n", p3b.overall_max_abs_z));
    j.push_str(&format!("    \"max_abs_stouffer_z\": {:.4},\n", p3b.max_abs_stouffer_z));
    j.push_str("    \"predictor_summaries\": [\n");
    for (idx, ps) in p3b.predictor_summaries.iter().enumerate() {
        let comma = if idx + 1 == p3b.predictor_summaries.len() { "" } else { "," };
        j.push_str(&format!(
            "      {{\"name\":\"{}\",\"total_heldout_solves\":{},\"mean_auc\":{:.6},\"mean_mi_bc\":{:.6},\"max_abs_z\":{:.4},\"stouffer_z\":{:.4}}}{}\n",
            ps.name, ps.total_heldout_solves, ps.mean_auc, ps.mean_mi_bc, ps.max_abs_z, ps.stouffer_z, comma
        ));
    }
    j.push_str("    ],\n    \"rows\": [\n");
    for (idx, r) in p3b.rows.iter().enumerate() {
        let comma = if idx + 1 == p3b.rows.len() { "" } else { "," };
        let mut pstr = String::new();
        for (pi, pm) in r.predictors.iter().enumerate() {
            let pcomma = if pi + 1 == r.predictors.len() { "" } else { "," };
            pstr.push_str(&format!(
                "{{\"name\":\"{}\",\"train_fit_exact\":{},\"heldout_exact_solves\":{},\"auc_msb\":{:.5},\"z_msb\":{:.3},\"mi_bc_msb\":{:.6}}}{}",
                pm.name, pm.train_fit_exact, pm.heldout_exact_solves, pm.auc_msb, pm.z_msb, pm.mi_bc_msb, pcomma
            ));
        }
        j.push_str(&format!(
            "      {{\"bits\":{},\"p\":{},\"order\":{},\"cold_targets\":{},\"quad_ctrl_recovered\":{},\"quad_ctrl_auc\":{:.5},\"predictors\":[{}]}}{}\n",
            r.bits, r.p, r.order, r.cold_targets, r.quad_ctrl_recovered, r.quad_ctrl_auc, pstr, comma
        ));
    }
    j.push_str("    ]\n  },\n");

    // Panel 4
    j.push_str("  \"panel4\": {\n");
    j.push_str(&format!("    \"curves_count\": {},\n", p4.curves_count));
    j.push_str(&format!("    \"total_targets\": {},\n", p4.total_targets));
    j.push_str(&format!("    \"total_rho_verified\": {},\n", p4.total_rho_verified));
    j.push_str(&format!("    \"total_rho_restarts\": {},\n", p4.total_rho_restarts));
    j.push_str(&format!("    \"rho_peak_ram_bytes\": {},\n", p4.rho_peak_ram_bytes));
    j.push_str(&format!("    \"total_mobius_ec_solves\": {},\n", p4.total_mobius_ec_solves));
    j.push_str(&format!("    \"rho_ops30_ols\": {},\n", fmt_ols(&p4.rho_ops30_ols)));
    j.push_str(&format!("    \"rho_steps_ols\": {},\n", fmt_ols(&p4.rho_steps_ols)));
    j.push_str(&format!("    \"fwd_daa_ops30_ols\": {},\n", fmt_ols(&p4.fwd_daa_ops30_ols)));
    j.push_str(&format!("    \"fwd_mont_ops30_ols\": {},\n", fmt_ols(&p4.fwd_mont_ops30_ols)));
    j.push_str(&format!("    \"bits18_rho_over_fwd_ratio\": {:.4},\n", p4.bits18_rho_over_fwd_ratio));
    j.push_str("    \"rows\": [\n");
    for (idx, r) in p4.rows.iter().enumerate() {
        let comma = if idx + 1 == p4.rows.len() { "" } else { "," };
        j.push_str(&format!(
            "      {{\"bits\":{},\"p\":{},\"order\":{},\"log2_order\":{:.4},\"targets\":{},\"rho_verified\":{},\"rho_mean_steps\":{:.2},\"rho_mean_ops30\":{:.2},\"rho_mean_us\":{:.2},\"rho_total_restarts\":{},\"rho_peak_ram_bytes\":{},\"fwd_daa_mean_ops30\":{:.2},\"fwd_mont_mean_ops30\":{:.2},\"mobius_ec_solves\":{},\"rho_over_fwd_ops30_ratio\":{:.4}}}{}\n",
            r.bits, r.p, r.order, r.log2_order, r.targets, r.rho_verified, r.rho_mean_steps,
            r.rho_mean_ops30, r.rho_mean_us, r.rho_total_restarts, r.rho_peak_ram_bytes,
            r.fwd_daa_mean_ops30, r.fwd_mont_mean_ops30, r.mobius_ec_solves,
            r.rho_over_fwd_ops30_ratio, comma
        ));
    }
    j.push_str("    ]\n  }\n}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    fs::write(&out_path, j).expect("write results JSON");

    eprintln!(
        "Wave 99D DONE in {:.3}s | P1 F2={}/{} n14_gray={:.1}x n14_dir={:.1}x n18_gray={:.1}x | P2 SLP={}/{} DAA_OLS={:.4} Mobius={}/{} | P3A div={}/{} full_interp={}/{} low_hankel={}/{} | P3B solves={} AUC={:.4} MI={:.5} max|Z|={:.2} | P4 rho={}/{} OLS={:.4}",
        elapsed_s,
        p1.total_f2_matches, p1.total_f2_trials, p1.ratio_n14_gray_fmul, p1.ratio_n14_direct_ops, p1.ratio_n18_gray_fmul,
        p2.total_slp_matches, p2.total_slp_trials, p2.daa_ols.slope, p2.total_mobius_recovered, p2.total_mobius_trials,
        p3a.total_div_poly_eval_exact, p3a.total_div_poly_pairs, p3a.curves_full_interp_deg_ge_m_minus_2, p3a.curves_count,
        p3a.curves_low_rank_hankel, p3a.curves_count,
        p3b.total_panel4_probe_solves, p3b.overall_mean_auc, p3b.overall_mean_mi_bc, p3b.overall_max_abs_z,
        p4.total_rho_verified, p4.total_targets, p4.rho_ops30_ols.slope
    );
}
