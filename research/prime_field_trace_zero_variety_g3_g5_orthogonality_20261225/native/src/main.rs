#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_trace_zero_orthogonality::{
    fit_ols, run_panel1, run_panel2, run_panel3, OlsFit, Panel1CurveRow, Panel2CurveRow,
    Panel3FpRow, Panel3G3Row, SeedsConfig,
};

fn fmt_ols(o: OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"n\": {}}}",
        o.slope, o.intercept, o.r2, o.ci95_low, o.ci95_high, o.n
    )
}

fn fmt_p1_row(r: &Panel1CurveRow) -> String {
    format!(
        concat!(
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"ord_e1\": {}, \"trace\": {}, ",
            "\"ord_g3\": \"{}\", \"ord_e3\": \"{}\", \"ord_g5\": \"{}\", \"ord_e5\": \"{}\", ",
            "\"order_id_g3_ok\": {}, \"order_id_g5_ok\": {}, ",
            "\"fp3_tested\": {}, \"fp3_tr_in_fp_ok\": {}, \"fp3_proj_tr_zero_ok\": {}, \"fp3_proj_ord_annih_ok\": {}, ",
            "\"fp5_tested\": {}, \"fp5_tr_in_fp_ok\": {}, \"fp5_proj_tr_zero_ok\": {}, \"fp5_proj_ord_annih_ok\": {}, ",
            "\"g3_fb_signed_size\": {}, \"g3_fb_ratio_to_p\": {:.6}, \"g3_fb_tr_zero_ok\": {}, ",
            "\"g3_s3_relations_verified\": {}, ",
            "\"g5_rho_log2_cost\": {:.6}, \"g5_gaudry_log2_cost\": {:.6}, \"g5_gttd_log2_cost\": {:.6}, \"fp_rho_log2_cost\": {:.6}}}"
        ),
        r.bits, r.p, r.a, r.b, r.ord_e1, r.trace,
        r.ord_g3, r.ord_e3, r.ord_g5, r.ord_e5,
        r.order_id_g3_ok, r.order_id_g5_ok,
        r.fp3_tested, r.fp3_tr_in_fp_ok, r.fp3_proj_tr_zero_ok, r.fp3_proj_ord_annih_ok,
        r.fp5_tested, r.fp5_tr_in_fp_ok, r.fp5_proj_tr_zero_ok, r.fp5_proj_ord_annih_ok,
        r.g3_fb_signed_size, r.g3_fb_ratio_to_p, r.g3_fb_tr_zero_ok,
        r.g3_s3_relations_verified,
        r.g5_rho_log2_cost, r.g5_gaudry_log2_cost, r.g5_gttd_log2_cost, r.fp_rho_log2_cost
    )
}

fn fmt_p2_row(r: &Panel2CurveRow) -> String {
    format!(
        concat!(
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"ord_e1\": {}, \"trace\": {}, ",
            "\"fp3_binomial\": {}, \"fp5_binomial\": {}, ",
            "\"ord_g3\": \"{}\", \"ord_g5\": \"{}\", ",
            "\"g3_cyclotomic_mod_ok\": {}, \"g5_cyclotomic_mod_ok\": {}, ",
            "\"gcd_n_g3\": {}, \"gcd_n_g5\": {}, ",
            "\"fp3_base_tested\": {}, \"fp3_frob_fixed_ok\": {}, \"fp3_tr_eq_3p_ok\": {}, \"fp3_proj_zero_ok\": {}, ",
            "\"fp5_base_tested\": {}, \"fp5_frob_fixed_ok\": {}, \"fp5_tr_eq_5p_ok\": {}, \"fp5_proj_zero_ok\": {}, ",
            "\"mixing_trials\": {}, \"mixing_tr_recovery_ok\": {}, \"mixing_pure_g3_induced_fp_rels\": {}, \"mixing_full_decoupled_ok\": {}}}"
        ),
        r.bits, r.p, r.a, r.b, r.ord_e1, r.trace,
        r.fp3_binomial, r.fp5_binomial,
        r.ord_g3, r.ord_g5,
        r.g3_cyclotomic_mod_ok, r.g5_cyclotomic_mod_ok,
        r.gcd_n_g3, r.gcd_n_g5,
        r.fp3_base_tested, r.fp3_frob_fixed_ok, r.fp3_tr_eq_3p_ok, r.fp3_proj_zero_ok,
        r.fp5_base_tested, r.fp5_frob_fixed_ok, r.fp5_tr_eq_5p_ok, r.fp5_proj_zero_ok,
        r.mixing_trials, r.mixing_tr_recovery_ok, r.mixing_pure_g3_induced_fp_rels, r.mixing_full_decoupled_ok
    )
}

fn fmt_p3_fp_row(r: &Panel3FpRow) -> String {
    format!(
        concat!(
            "    {{\"bits\": {}, \"p\": {}, \"ord_e1\": {}, \"targets\": {}, ",
            "\"native_verified\": {}, \"fp3_verified\": {}, ",
            "\"native_mean_ops\": {:.4}, \"fp3_mean_ops\": {:.4}, \"ops_parity_ratio\": {:.6}, ",
            "\"native_mean_fmuls\": {:.4}, \"fp3_mean_fmuls\": {:.4}, \"fmul_overhead_ratio\": {:.6}, ",
            "\"native_mean_ms\": {:.6}, \"fp3_mean_ms\": {:.6}, \"wall_overhead_ratio\": {:.6}}}"
        ),
        r.bits, r.p, r.ord_e1, r.targets,
        r.native_verified, r.fp3_verified,
        r.native_mean_ops, r.fp3_mean_ops, r.ops_parity_ratio,
        r.native_mean_fmuls, r.fp3_mean_fmuls, r.fmul_overhead_ratio,
        r.native_mean_ms, r.fp3_mean_ms, r.wall_overhead_ratio
    )
}

fn fmt_p3_g3_row(r: &Panel3G3Row) -> String {
    format!(
        concat!(
            "    {{\"bits\": {}, \"p\": {}, \"ord_e1\": {}, \"ord_g3\": {}, \"r3_prime\": {}, ",
            "\"targets\": {}, \"verified\": {}, \"mean_ops\": {:.4}, \"mean_fmuls\": {:.4}, \"mean_ms\": {:.6}}}"
        ),
        r.bits, r.p, r.ord_e1, r.ord_g3, r.r3_prime,
        r.targets, r.verified, r.mean_ops, r.mean_fmuls, r.mean_ms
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
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t_all = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = SeedsConfig::from_json_str(&seeds_text);

    let t1 = Instant::now();
    let p1_rows = run_panel1(&cfg);
    let p1_wall_s = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let p2_rows = run_panel2(&cfg);
    let p2_wall_s = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    let (p3_fp_rows, p3_g3_rows) = run_panel3(&cfg);
    let p3_wall_s = t3.elapsed().as_secs_f64();

    let total_wall_s = t_all.elapsed().as_secs_f64();

    // Panel 1 summary
    let p1_curves = p1_rows.len();
    let p1_order_g3_ok = p1_rows.iter().filter(|r| r.order_id_g3_ok).count();
    let p1_order_g5_ok = p1_rows.iter().filter(|r| r.order_id_g5_ok).count();
    let p1_fp3_tested: usize = p1_rows.iter().map(|r| r.fp3_tested).sum();
    let p1_fp3_tr_ok: usize = p1_rows.iter().map(|r| r.fp3_tr_in_fp_ok).sum();
    let p1_fp3_proj_ok: usize = p1_rows.iter().map(|r| r.fp3_proj_tr_zero_ok).sum();
    let p1_fp3_ord_ok: usize = p1_rows.iter().map(|r| r.fp3_proj_ord_annih_ok).sum();
    let p1_fp5_tested: usize = p1_rows.iter().map(|r| r.fp5_tested).sum();
    let p1_fp5_tr_ok: usize = p1_rows.iter().map(|r| r.fp5_tr_in_fp_ok).sum();
    let p1_fp5_proj_ok: usize = p1_rows.iter().map(|r| r.fp5_proj_tr_zero_ok).sum();
    let p1_fp5_ord_ok: usize = p1_rows.iter().map(|r| r.fp5_proj_ord_annih_ok).sum();
    let p1_fb_total: usize = p1_rows.iter().map(|r| r.g3_fb_signed_size).sum();
    let p1_fb_tr_ok: usize = p1_rows.iter().map(|r| r.g3_fb_tr_zero_ok).sum();
    let p1_fb_mean_ratio =
        p1_rows.iter().map(|r| r.g3_fb_ratio_to_p).sum::<f64>() / (p1_curves as f64);
    let p1_s3_rels: usize = p1_rows.iter().map(|r| r.g3_s3_relations_verified).sum();
    let p1_xs: Vec<f64> = p1_rows.iter().map(|r| (r.p as f64).log2()).collect();
    let p1_g5_rho_ols = fit_ols(&p1_xs, &p1_rows.iter().map(|r| r.g5_rho_log2_cost).collect::<Vec<_>>());
    let p1_g5_gttd_ols = fit_ols(&p1_xs, &p1_rows.iter().map(|r| r.g5_gttd_log2_cost).collect::<Vec<_>>());
    let p1_fp_rho_ols = fit_ols(&p1_xs, &p1_rows.iter().map(|r| r.fp_rho_log2_cost).collect::<Vec<_>>());

    // Panel 2 summary
    let p2_curves = p2_rows.len();
    let p2_g3_cyc_ok = p2_rows.iter().filter(|r| r.g3_cyclotomic_mod_ok).count();
    let p2_g5_cyc_ok = p2_rows.iter().filter(|r| r.g5_cyclotomic_mod_ok).count();
    let p2_g3_coprime = p2_rows.iter().filter(|r| r.gcd_n_g3 == 1).count();
    let p2_g5_coprime = p2_rows.iter().filter(|r| r.gcd_n_g5 == 1).count();
    let p2_fp3_tested: usize = p2_rows.iter().map(|r| r.fp3_base_tested).sum();
    let p2_fp3_frob_ok: usize = p2_rows.iter().map(|r| r.fp3_frob_fixed_ok).sum();
    let p2_fp3_tr_ok: usize = p2_rows.iter().map(|r| r.fp3_tr_eq_3p_ok).sum();
    let p2_fp3_proj_zero: usize = p2_rows.iter().map(|r| r.fp3_proj_zero_ok).sum();
    let p2_fp5_tested: usize = p2_rows.iter().map(|r| r.fp5_base_tested).sum();
    let p2_fp5_frob_ok: usize = p2_rows.iter().map(|r| r.fp5_frob_fixed_ok).sum();
    let p2_fp5_tr_ok: usize = p2_rows.iter().map(|r| r.fp5_tr_eq_5p_ok).sum();
    let p2_fp5_proj_zero: usize = p2_rows.iter().map(|r| r.fp5_proj_zero_ok).sum();
    let p2_mix_trials: usize = p2_rows.iter().map(|r| r.mixing_trials).sum();
    let p2_mix_tr_ok: usize = p2_rows.iter().map(|r| r.mixing_tr_recovery_ok).sum();
    let p2_mix_induced: usize = p2_rows.iter().map(|r| r.mixing_pure_g3_induced_fp_rels).sum();
    let p2_mix_decoupled: usize = p2_rows.iter().map(|r| r.mixing_full_decoupled_ok).sum();

    // Panel 3 summary
    let p3_fp_curves = p3_fp_rows.len();
    let p3_fp_nat_ver: usize = p3_fp_rows.iter().map(|r| r.native_verified).sum();
    let p3_fp_ext_ver: usize = p3_fp_rows.iter().map(|r| r.fp3_verified).sum();
    let p3_fp_tot_tgt: usize = p3_fp_rows.iter().map(|r| r.targets).sum();
    let p3_mean_ops_parity =
        p3_fp_rows.iter().map(|r| r.ops_parity_ratio).sum::<f64>() / (p3_fp_curves as f64);
    let p3_mean_fmul_overhead =
        p3_fp_rows.iter().map(|r| r.fmul_overhead_ratio).sum::<f64>() / (p3_fp_curves as f64);
    let p3_min_fmul_overhead = p3_fp_rows
        .iter()
        .map(|r| r.fmul_overhead_ratio)
        .fold(f64::INFINITY, f64::min);
    let p3_max_fmul_overhead = p3_fp_rows
        .iter()
        .map(|r| r.fmul_overhead_ratio)
        .fold(0.0_f64, f64::max);
    let p3_mean_wall_overhead =
        p3_fp_rows.iter().map(|r| r.wall_overhead_ratio).sum::<f64>() / (p3_fp_curves as f64);

    let p3_fp_logn: Vec<f64> = p3_fp_rows.iter().map(|r| (r.ord_e1 as f64).log2()).collect();
    let p3_nat_ops_ols = fit_ols(
        &p3_fp_logn,
        &p3_fp_rows.iter().map(|r| r.native_mean_ops.log2()).collect::<Vec<_>>(),
    );
    let p3_ext_ops_ols = fit_ols(
        &p3_fp_logn,
        &p3_fp_rows.iter().map(|r| r.fp3_mean_ops.log2()).collect::<Vec<_>>(),
    );

    let p3_g3_curves = p3_g3_rows.len();
    let p3_g3_ver: usize = p3_g3_rows.iter().map(|r| r.verified).sum();
    let p3_g3_tgt: usize = p3_g3_rows.iter().map(|r| r.targets).sum();
    let p3_g3_logp: Vec<f64> = p3_g3_rows.iter().map(|r| (r.p as f64).log2()).collect();
    let p3_g3_logr3: Vec<f64> = p3_g3_rows.iter().map(|r| (r.r3_prime as f64).log2()).collect();
    let p3_g3_logops: Vec<f64> = p3_g3_rows.iter().map(|r| r.mean_ops.log2()).collect();
    let p3_g3_vs_p_ols = fit_ols(&p3_g3_logp, &p3_g3_logops);
    let p3_g3_vs_r3_ols = fit_ols(&p3_g3_logr3, &p3_g3_logops);

    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-TRACE-ZERO-VARIETY-G3-G5-ORTHOGONALITY-20261225\",\n",
            "  \"spec_id\": \"EXP-PTZV-001\",\n",
            "  \"master_seed\": {},\n",
            "  \"timing_s\": {{\"panel1\": {:.4}, \"panel2\": {:.4}, \"panel3\": {:.4}, \"total\": {:.4}}},\n",
            "  \"panel1_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"order_id_g3_ok\": {},\n",
            "    \"order_id_g5_ok\": {},\n",
            "    \"fp3_points_tested\": {},\n",
            "    \"fp3_tr_in_fp_ok\": {},\n",
            "    \"fp3_proj_tr_zero_ok\": {},\n",
            "    \"fp3_proj_ord_annih_ok\": {},\n",
            "    \"fp5_points_tested\": {},\n",
            "    \"fp5_tr_in_fp_ok\": {},\n",
            "    \"fp5_proj_tr_zero_ok\": {},\n",
            "    \"fp5_proj_ord_annih_ok\": {},\n",
            "    \"g3_fb_total_signed\": {},\n",
            "    \"g3_fb_tr_zero_ok\": {},\n",
            "    \"g3_fb_mean_ratio_to_p\": {:.6},\n",
            "    \"g3_s3_relations_verified\": {},\n",
            "    \"g5_rho_ols_vs_log2_p\": {},\n",
            "    \"g5_gttd_ols_vs_log2_p\": {},\n",
            "    \"fp_rho_ols_vs_log2_p\": {}\n",
            "  }},\n",
            "  \"panel2_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"g3_cyclotomic_mod_ok\": {},\n",
            "    \"g5_cyclotomic_mod_ok\": {},\n",
            "    \"gcd_n_g3_eq_1_curves\": {},\n",
            "    \"gcd_n_g5_eq_1_curves\": {},\n",
            "    \"fp3_base_tested\": {},\n",
            "    \"fp3_frob_fixed_ok\": {},\n",
            "    \"fp3_tr_eq_3p_ok\": {},\n",
            "    \"fp3_proj_zero_ok\": {},\n",
            "    \"fp5_base_tested\": {},\n",
            "    \"fp5_frob_fixed_ok\": {},\n",
            "    \"fp5_tr_eq_5p_ok\": {},\n",
            "    \"fp5_proj_zero_ok\": {},\n",
            "    \"mixing_trials\": {},\n",
            "    \"mixing_tr_recovery_ok\": {},\n",
            "    \"mixing_pure_g3_induced_fp_rels\": {},\n",
            "    \"mixing_full_decoupled_ok\": {}\n",
            "  }},\n",
            "  \"panel3_summary\": {{\n",
            "    \"fp_curves\": {},\n",
            "    \"fp_targets_per_arm\": {},\n",
            "    \"fp_native_verified\": {},\n",
            "    \"fp_ext_verified\": {},\n",
            "    \"mean_ops_parity_ratio\": {:.6},\n",
            "    \"mean_fmul_overhead_ratio\": {:.6},\n",
            "    \"min_fmul_overhead_ratio\": {:.6},\n",
            "    \"max_fmul_overhead_ratio\": {:.6},\n",
            "    \"mean_wall_overhead_ratio\": {:.6},\n",
            "    \"native_ops_ols_vs_log2_n\": {},\n",
            "    \"fp3_ext_ops_ols_vs_log2_n\": {},\n",
            "    \"g3_curves\": {},\n",
            "    \"g3_targets_total\": {},\n",
            "    \"g3_verified\": {},\n",
            "    \"g3_ops_ols_vs_log2_p\": {},\n",
            "    \"g3_ops_ols_vs_log2_r3\": {}\n",
            "  }},\n",
            "  \"panel1_rows\": [\n{}\n  ],\n",
            "  \"panel2_rows\": [\n{}\n  ],\n",
            "  \"panel3_fp_rows\": [\n{}\n  ],\n",
            "  \"panel3_g3_rows\": [\n{}\n  ]\n",
            "}}\n"
        ),
        cfg.master_seed,
        p1_wall_s, p2_wall_s, p3_wall_s, total_wall_s,
        p1_curves, p1_order_g3_ok, p1_order_g5_ok,
        p1_fp3_tested, p1_fp3_tr_ok, p1_fp3_proj_ok, p1_fp3_ord_ok,
        p1_fp5_tested, p1_fp5_tr_ok, p1_fp5_proj_ok, p1_fp5_ord_ok,
        p1_fb_total, p1_fb_tr_ok, p1_fb_mean_ratio, p1_s3_rels,
        fmt_ols(p1_g5_rho_ols), fmt_ols(p1_g5_gttd_ols), fmt_ols(p1_fp_rho_ols),
        p2_curves, p2_g3_cyc_ok, p2_g5_cyc_ok, p2_g3_coprime, p2_g5_coprime,
        p2_fp3_tested, p2_fp3_frob_ok, p2_fp3_tr_ok, p2_fp3_proj_zero,
        p2_fp5_tested, p2_fp5_frob_ok, p2_fp5_tr_ok, p2_fp5_proj_zero,
        p2_mix_trials, p2_mix_tr_ok, p2_mix_induced, p2_mix_decoupled,
        p3_fp_curves, p3_fp_tot_tgt, p3_fp_nat_ver, p3_fp_ext_ver,
        p3_mean_ops_parity, p3_mean_fmul_overhead, p3_min_fmul_overhead, p3_max_fmul_overhead, p3_mean_wall_overhead,
        fmt_ols(p3_nat_ops_ols), fmt_ols(p3_ext_ops_ols),
        p3_g3_curves, p3_g3_tgt, p3_g3_ver,
        fmt_ols(p3_g3_vs_p_ols), fmt_ols(p3_g3_vs_r3_ols),
        p1_rows.iter().map(fmt_p1_row).collect::<Vec<_>>().join(",\n"),
        p2_rows.iter().map(fmt_p2_row).collect::<Vec<_>>().join(",\n"),
        p3_fp_rows.iter().map(fmt_p3_fp_row).collect::<Vec<_>>().join(",\n"),
        p3_g3_rows.iter().map(fmt_p3_g3_row).collect::<Vec<_>>().join(",\n"),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out parent");
    }
    fs::write(&out_path, json).expect("write results.json");

    eprintln!(
        "Wave 73B complete in {:.3}s | P1: {}/{} ord, {}/{} Fp3, {}/{} Fp5, {} G3-S3 rels | P2: {}/{} cyc+coprime, {}/{} Fp3 & {}/{} Fp5 annih, {}/{} decoupled ({} induced) | P3: {}/{} nat, {}/{} ext ({:.2}x fmul), {}/{} G3 (slope {:.4} vs log2 p)",
        total_wall_s,
        p1_order_g3_ok, p1_curves,
        p1_fp3_proj_ok, p1_fp3_tested,
        p1_fp5_proj_ok, p1_fp5_tested,
        p1_s3_rels,
        p2_g3_coprime, p2_curves,
        p2_fp3_proj_zero, p2_fp3_tested,
        p2_fp5_proj_zero, p2_fp5_tested,
        p2_mix_decoupled, p2_mix_trials, p2_mix_induced,
        p3_fp_nat_ver, p3_fp_tot_tgt,
        p3_fp_ext_ver, p3_fp_tot_tgt,
        p3_mean_fmul_overhead,
        p3_g3_ver, p3_g3_tgt,
        p3_g3_vs_p_ols.slope
    );
}
