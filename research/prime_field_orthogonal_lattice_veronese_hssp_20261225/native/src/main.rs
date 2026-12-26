#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_orth_veronese_hssp::ec::{sample_prime_order_curve, Curve, SplitMix64};
use prime_orth_veronese_hssp::{
    parse_seeds_json, run_panel1, run_panel2, run_panel3, LatticeArmStats, OlsFit,
};

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6},\"n\":{}}}",
        f.slope, f.intercept, f.r2, f.ci95_lo, f.ci95_hi, f.n
    )
}

fn fmt_arm(a: &LatticeArmStats) -> String {
    format!(
        "{{\"label\":\"{}\",\"total_vectors\":{},\"orth_verified\":{},\"parity_verified\":{},\"zero_hits_orth\":{},\"zero_hits_rand\":{},\"smooth_hits_orth\":{},\"smooth_hits_rand\":{},\"smooth_rate_orth\":{:.6},\"smooth_rate_rand\":{:.6},\"smooth_z_vs_rand\":{:.4},\"smooth_z_vs_null\":{:.4},\"chi2_stat\":{:.4},\"chi2_z\":{:.4},\"ks_d\":{:.6},\"ks_p\":{:.6},\"mean_norm_ratio\":{:.4}}}",
        a.label,
        a.total_vectors,
        a.orth_verified,
        a.parity_verified,
        a.zero_hits_orth,
        a.zero_hits_rand,
        a.smooth_hits_orth,
        a.smooth_hits_rand,
        (a.smooth_hits_orth as f64) / (a.total_vectors as f64),
        (a.smooth_hits_rand as f64) / (a.total_vectors as f64),
        a.smooth_z_vs_rand,
        a.smooth_z_vs_null,
        a.chi2_stat,
        a.chi2_z,
        a.ks_d,
        a.ks_p,
        a.mean_norm_ratio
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
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown flag: {}", other),
        }
    }
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let t_total = Instant::now();
    let text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let manifest = parse_seeds_json(&text);

    // Sample Panel 2 curve corpus (24 prime-order curves 16..28b), shared by Control 1C and Panel 2
    let mut rng_c2 = SplitMix64::new(manifest.stream_panel2_curve_gen);
    let panel2_curves: Vec<Curve> = manifest
        .panel2_curve_bits
        .iter()
        .map(|&b| sample_prime_order_curve(&mut rng_c2, b))
        .collect();

    let t1 = Instant::now();
    let p1 = run_panel1(&manifest, &panel2_curves);
    let p1_s = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let p2 = run_panel2(&manifest, &panel2_curves);
    let p2_s = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    let p3 = run_panel3(&manifest);
    let p3_s = t3.elapsed().as_secs_f64();

    let total_s = t_total.elapsed().as_secs_f64();

    let mut json = String::new();
    json.push_str("{\n");
    json.push_str(&format!("  \"study_id\": \"{}\",\n", manifest.study_id));
    json.push_str(&format!("  \"master_seed\": {},\n", manifest.master_seed));
    json.push_str(&format!(
        "  \"timing_s\": {{\"panel1\":{:.4},\"panel2\":{:.4},\"panel3\":{:.4},\"total\":{:.4}}},\n",
        p1_s, p2_s, p3_s, total_s
    ));

    // Panel 1
    let regimes_json: Vec<String> = p1
        .hssp_by_regime
        .iter()
        .map(|&(n, m, s1, s2, gap, ms)| {
            format!(
                "{{\"n\":{},\"m\":{},\"stage1_ok\":{},\"stage2_ok\":{},\"mean_gap\":{:.3},\"mean_ms\":{:.3}}}",
                n, m, s1, s2, gap, ms
            )
        })
        .collect();
    json.push_str(&format!(
        "  \"panel1_summary\": {{\"hssp_total\":{},\"hssp_stage1_exact_z\":{},\"hssp_stage2_recovered\":{},\"hssp_mean_gap\":{:.4},\"hssp_mean_ms\":{:.4},\"hssp_by_regime\":[{}],\"hnp_total\":{},\"hnp_recovered\":{},\"hnp_mean_ms\":{:.4},\"collinear_total\":{},\"collinear_detected\":{},\"collinear_false_positives\":{}}},\n",
        p1.hssp_total,
        p1.hssp_stage1_exact_z,
        p1.hssp_stage2_recovered,
        p1.hssp_mean_gap,
        p1.hssp_mean_ms,
        regimes_json.join(","),
        p1.hnp_total,
        p1.hnp_recovered,
        p1.hnp_mean_ms,
        p1.collinear_total,
        p1.collinear_detected,
        p1.collinear_false_positives
    ));

    // Panel 2
    let dim_rows_json: Vec<String> = p2
        .by_dim
        .iter()
        .map(|d| {
            format!(
                "{{\"m\":{},\"vectors_per_arm\":{},\"x_mean_norm_ratio\":{:.4},\"xy_mean_norm_ratio\":{:.4},\"x_smooth_rate\":{:.6},\"xy_smooth_rate\":{:.6},\"rand_smooth_rate\":{:.6},\"x_zero_hits\":{},\"xy_zero_hits\":{}}}",
                d.m,
                d.vectors_per_arm,
                d.x_mean_norm_ratio,
                d.xy_mean_norm_ratio,
                d.x_smooth_rate,
                d.xy_smooth_rate,
                d.rand_smooth_rate,
                d.x_zero_hits,
                d.xy_zero_hits
            )
        })
        .collect();
    let curves_json: Vec<String> = panel2_curves
        .iter()
        .map(|c| {
            format!(
                "{{\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{}}}",
                c.bits, c.p, c.a, c.b, c.order
            )
        })
        .collect();
    json.push_str(&format!(
        "  \"panel2_summary\": {{\"num_curves\":{},\"total_orth_vectors\":{},\"total_orth_verified\":{},\"total_parity_verified\":{},\"x_arm\":{},\"xy_arm\":{},\"by_dim\":[{}],\"mitm_targets_tested\":{},\"mitm_ternary_x_hits\":{},\"mitm_group_transfers\":{},\"lll_ss_trials\":{},\"lll_ss_x_hits\":{},\"lll_ss_ternary_hits\":{},\"lll_ss_group_transfers\":{}}},\n",
        p2.num_curves,
        p2.total_orth_vectors,
        p2.total_orth_verified,
        p2.total_parity_verified,
        fmt_arm(&p2.x_arm),
        fmt_arm(&p2.xy_arm),
        dim_rows_json.join(","),
        p2.mitm_targets_tested,
        p2.mitm_ternary_x_hits,
        p2.mitm_group_transfers,
        p2.lll_ss_trials,
        p2.lll_ss_x_hits,
        p2.lll_ss_ternary_hits,
        p2.lll_ss_group_transfers
    ));
    json.push_str(&format!("  \"panel2_curves\": [{}],\n", curves_json.join(",")));

    // Panel 3
    let trows_json: Vec<String> = p3
        .target_rows
        .iter()
        .map(|r| {
            format!(
                "{{\"curve_idx\":{},\"bits\":{},\"order\":{},\"rho_ops30\":{},\"rho_ms\":{:.4},\"direct_ops30\":{},\"direct_ms\":{:.4},\"lll_ec_ops30\":{},\"lll_ops\":{},\"lll_total_ops30\":{},\"lll_ms\":{:.4},\"lll_calls\":{}}}",
                r.curve_idx,
                r.bits,
                r.order,
                r.rho.total_ops30,
                r.rho.wall_ms,
                r.direct_ic.total_ops30,
                r.direct_ic.wall_ms,
                r.lll_ic.ec_ops30,
                r.lll_ic.lll_ops,
                r.lll_ic.total_ops30,
                r.lll_ic.wall_ms,
                r.lll_ic.lll_calls
            )
        })
        .collect();
    json.push_str(&format!(
        "  \"panel3_summary\": {{\"num_curves\":{},\"rr_deg2_planted_total\":{},\"rr_deg2_planted_zero_det\":{},\"rr_deg2_random_total\":{},\"rr_deg2_random_zero_det\":{},\"rr_deg3_planted_total\":{},\"rr_deg3_planted_zero_det\":{},\"rr_deg3_random_total\":{},\"rr_deg3_random_zero_det\":{},\"veronese_deg2_arm\":{},\"veronese_deg3_arm\":{},\"total_targets\":{},\"rho_verified\":{},\"direct_ic_verified\":{},\"lll_ic_verified\":{},\"lll_slower_ops_both\":{},\"lll_slower_wall_both\":{},\"lll_slower_ops_curves\":{},\"lll_slower_wall_curves\":{},\"ols_rho_ops30\":{},\"ols_direct_ic_ops30\":{},\"ols_lll_ic_ops30\":{},\"bits18_mean_rho_ops30\":{:.2},\"bits18_mean_direct_ops30\":{:.2},\"bits18_mean_lll_ops30\":{:.2},\"bits18_mean_rho_ms\":{:.4},\"bits18_mean_direct_ms\":{:.4},\"bits18_mean_lll_ms\":{:.4}}},\n",
        p3.num_curves,
        p3.rr_deg2_planted_total,
        p3.rr_deg2_planted_zero_det,
        p3.rr_deg2_random_total,
        p3.rr_deg2_random_zero_det,
        p3.rr_deg3_planted_total,
        p3.rr_deg3_planted_zero_det,
        p3.rr_deg3_random_total,
        p3.rr_deg3_random_zero_det,
        fmt_arm(&p3.veronese_deg2_arm),
        fmt_arm(&p3.veronese_deg3_arm),
        p3.total_targets,
        p3.rho_verified,
        p3.direct_ic_verified,
        p3.lll_ic_verified,
        p3.lll_slower_ops_both,
        p3.lll_slower_wall_both,
        p3.lll_slower_ops_curves,
        p3.lll_slower_wall_curves,
        fmt_ols(&p3.ols_rho_ops30),
        fmt_ols(&p3.ols_direct_ic_ops30),
        fmt_ols(&p3.ols_lll_ic_ops30),
        p3.bits18_mean_rho_ops30,
        p3.bits18_mean_direct_ops30,
        p3.bits18_mean_lll_ops30,
        p3.bits18_mean_rho_ms,
        p3.bits18_mean_direct_ms,
        p3.bits18_mean_lll_ms
    ));
    json.push_str(&format!("  \"panel3_target_rows\": [{}]\n", trows_json.join(",")));
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, json).expect("write results.json");

    eprintln!(
        "Wave 61D done in {:.3}s (P1={:.3}s P2={:.3}s P3={:.3}s): HSSP {}/{}, HNP {}/{}, Coll {}/{}, Orth {} ({} ok), MITM hits {} (0? {}), Solvers rho/dir/lll {}/{}/{} (lll slower ops {}/{}, wall {}/{})",
        total_s,
        p1_s,
        p2_s,
        p3_s,
        p1.hssp_stage2_recovered,
        p1.hssp_total,
        p1.hnp_recovered,
        p1.hnp_total,
        p1.collinear_detected,
        p1.collinear_total,
        p2.total_orth_vectors,
        p2.total_orth_verified,
        p2.mitm_ternary_x_hits,
        p2.mitm_group_transfers,
        p3.rho_verified,
        p3.direct_ic_verified,
        p3.lll_ic_verified,
        p3.lll_slower_ops_both,
        p3.total_targets,
        p3.lll_slower_wall_both,
        p3.total_targets,
    );
}
