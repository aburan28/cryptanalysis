#![forbid(unsafe_code)]

use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;
use std::time::Instant;

use bin_prime_largeprime_multitarget_portfolio::panel1_fp_star::{
    run_panel1, FpArmMetrics, FpPrimeRecord, Panel1Report,
};
use bin_prime_largeprime_multitarget_portfolio::panel2_ec_lp::{
    run_panel2, EcIcArmResult, EcLpCurveRecord, Panel2Report,
};
use bin_prime_largeprime_multitarget_portfolio::panel3_batch_portfolio::{
    run_panel3, BatchCellResult, BatchCurveRecord, Panel3Report,
};
use bin_prime_largeprime_multitarget_portfolio::rng::{parse_seeds_json, OlsFit};

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"slope_se\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6},\"n\":{}}}",
        f.slope, f.intercept, f.r2, f.slope_se, f.ci95_lo, f.ci95_hi, f.n
    )
}

fn fmt_fp_arm(a: &FpArmMetrics) -> String {
    format!(
        "{{\"arm\":\"{}\",\"trials\":{},\"full_rels\":{},\"partials_1lp\":{},\"partials_2lp\":{},\"merge_ops\":{},\"la_ops\":{},\"online_ops_total\":{},\"charged_ops_total\":{},\"used_wiedemann\":{},\"targets_verified\":{},\"targets_total\":{},\"wall_ms\":{:.3}}}",
        a.arm,
        a.trials,
        a.full_rels,
        a.partials_1lp,
        a.partials_2lp,
        a.merge_ops,
        a.la_ops,
        a.online_ops_total,
        a.charged_ops_total,
        a.used_wiedemann,
        a.targets_verified,
        a.targets_total,
        a.wall_ms
    )
}

fn fmt_ec_arm(a: &EcIcArmResult) -> String {
    let ps = &a.peel_stats;
    format!(
        "{{\"arm\":\"{}\",\"fb_size\":{},\"lp_size\":{},\"table_build_ops\":{},\"collection_trials\":{},\"merge_ops\":{},\"la_ops\":{},\"online_ops_mean\":{:.3},\"total_charged_ops\":{},\"oracle_floor_ops\":{},\"used_wiedemann\":{},\"verified\":{},\"total\":{},\"peel_stats\":{{\"lp_pool_size\":{},\"raw_partials\":{},\"raw_1lp\":{},\"raw_2lp\":{},\"raw_vertices_touched\":{},\"core_vertices\":{},\"core_edges\":{},\"peeled_vertices\":{},\"giant_comp_size\":{},\"percolation_ratio_onset\":{:.6},\"percolation_ratio_end\":{:.6},\"cycles_extracted\":{}}}}}",
        a.arm,
        a.fb_size,
        a.lp_size,
        a.table_build_ops,
        a.collection_trials,
        a.merge_ops,
        a.la_ops,
        a.online_ops_mean,
        a.total_charged_ops,
        a.oracle_floor_ops,
        a.used_wiedemann,
        a.verified,
        a.total,
        ps.lp_pool_size,
        ps.raw_partials,
        ps.raw_1lp,
        ps.raw_2lp,
        ps.raw_vertices_touched,
        ps.core_vertices,
        ps.core_edges,
        ps.peeled_vertices,
        ps.giant_comp_size,
        ps.percolation_ratio_onset,
        ps.percolation_ratio_end,
        ps.cycles_extracted
    )
}

fn fmt_ec_rec(r: &EcLpCurveRecord) -> String {
    format!(
        "{{\"curve_id\":\"{}\",\"family\":\"{}\",\"order_r\":{},\"aut_size\":{},\"n_orb\":{},\"arm_0lp\":{},\"arm_1lp\":{},\"arm_2lp\":{},\"rho_mean_ops\":{:.3},\"rho_s_norm\":{:.6},\"rho_verified\":{},\"rho_total\":{},\"ratio_0lp_vs_rho\":{:.6},\"ratio_1lp_vs_rho\":{:.6},\"ratio_2lp_vs_rho\":{:.6},\"ratio_2lp_oracle_vs_rho\":{:.6}}}",
        r.curve_id,
        r.family,
        r.order_r,
        r.aut_size,
        r.n_orb,
        fmt_ec_arm(&r.arm_0lp),
        fmt_ec_arm(&r.arm_1lp),
        fmt_ec_arm(&r.arm_2lp),
        r.rho_mean_ops,
        r.rho_s_norm,
        r.rho_verified,
        r.rho_total,
        r.ratio_0lp_vs_rho,
        r.ratio_1lp_vs_rho,
        r.ratio_2lp_vs_rho,
        r.ratio_2lp_oracle_vs_rho
    )
}

fn fmt_batch_cell(c: &BatchCellResult) -> String {
    format!(
        "{{\"batch_l\":{},\"ic_total_ops\":{:.3},\"ic_per_target_ops\":{:.3},\"ic_verified\":{},\"ks_rho_mean_total_ops\":{:.3},\"ks_rho_per_target_ops\":{:.3},\"ks_rho_cv\":{:.6},\"ks_rho_verified\":{},\"ks_rho_total_checks\":{},\"ratio_ic_to_ks\":{:.6},\"best_par_ratio\":{:.6},\"best_par_p_ic\":{:.4},\"best_seq_ratio\":{:.6},\"best_seq_cutoff_mult\":{:.4},\"par_beats_rho\":{},\"seq_beats_rho\":{}}}",
        c.batch_l,
        c.ic_total_ops,
        c.ic_per_target_ops,
        c.ic_verified,
        c.ks_rho_mean_total_ops,
        c.ks_rho_per_target_ops,
        c.ks_rho_cv,
        c.ks_rho_verified,
        c.ks_rho_total_checks,
        c.ratio_ic_to_ks,
        c.best_par_ratio,
        c.best_par_p_ic,
        c.best_seq_ratio,
        c.best_seq_cutoff_mult,
        c.par_beats_rho,
        c.seq_beats_rho
    )
}

fn fmt_batch_rec(r: &BatchCurveRecord) -> String {
    let cells_json: Vec<String> = r.cells.iter().map(fmt_batch_cell).collect();
    format!(
        "{{\"curve_id\":\"{}\",\"family\":\"{}\",\"order_r\":{},\"aut_size\":{},\"n_orb\":{},\"fb_size\":{},\"ic_setup_ops\":{},\"ic_mean_online_ops\":{:.3},\"amgm_product_ratio\":{:.6},\"breakeven_l_ideal\":{:.3},\"ks_total_ols_vs_l\":{},\"ks_per_target_ols_vs_l\":{},\"cells\":[{}]}}",
        r.curve_id,
        r.family,
        r.order_r,
        r.aut_size,
        r.n_orb,
        r.fb_size,
        r.ic_setup_ops,
        r.ic_mean_online_ops,
        r.amgm_product_ratio,
        r.breakeven_l_ideal,
        fmt_ols(&r.ks_total_ols_vs_l),
        fmt_ols(&r.ks_per_target_ols_vs_l),
        cells_json.join(",")
    )
}

fn serialize_results(
    study_id: &str,
    wall_s: f64,
    p1: &Panel1Report,
    p2: &Panel2Report,
    p3: &Panel3Report,
) -> String {
    let mut s = String::with_capacity(1 << 18);
    writeln!(s, "{{").unwrap();
    writeln!(s, "  \"study_id\": \"{study_id}\",").unwrap();
    writeln!(s, "  \"wall_s\": {wall_s:.4},").unwrap();
    writeln!(
        s,
        "  \"resolves_leads\": [\"LEAD-ICB-large-prime-variants\", \"LEAD-ICB-multi-target-and-portfolio\"],"
    )
    .unwrap();

    // Panel 1
    let p1_recs: Vec<String> = p1
        .records
        .iter()
        .map(|r: &FpPrimeRecord| {
            format!(
                "{{\"bits\":{},\"p\":{},\"q\":{},\"g\":{},\"fb_size\":{},\"b_max\":{},\"b_lp\":{},\"arm_0lp\":{},\"arm_1lp\":{},\"arm_2lp\":{},\"rho_mean_ops\":{:.3},\"rho_verified\":{},\"rho_total\":{},\"trial_ratio_0_to_1\":{:.6},\"trial_ratio_0_to_2\":{:.6},\"ops_ratio_2lp_to_rho\":{:.6}}}",
                r.bits,
                r.p,
                r.q,
                r.g,
                r.fb_size,
                r.b_max,
                r.b_lp,
                fmt_fp_arm(&r.arm_0lp),
                fmt_fp_arm(&r.arm_1lp),
                fmt_fp_arm(&r.arm_2lp),
                r.rho_mean_ops,
                r.rho_verified,
                r.rho_total,
                r.trial_ratio_0_to_1,
                r.trial_ratio_0_to_2,
                r.ops_ratio_2lp_to_rho
            )
        })
        .collect();
    writeln!(s, "  \"panel1_summary\": {{").unwrap();
    writeln!(s, "    \"safe_primes_count\": {},", p1.records.len()).unwrap();
    writeln!(s, "    \"total_solves\": {},", p1.total_solves).unwrap();
    writeln!(s, "    \"verified_solves\": {},", p1.verified_solves).unwrap();
    writeln!(s, "    \"mean_trial_speedup_1lp\": {:.6},", p1.mean_trial_speedup_1lp).unwrap();
    writeln!(s, "    \"mean_trial_speedup_2lp\": {:.6},", p1.mean_trial_speedup_2lp).unwrap();
    writeln!(
        s,
        "    \"mean_trial_speedup_2lp_32b\": {:.6},",
        p1.mean_trial_speedup_2lp_32b
    )
    .unwrap();
    writeln!(
        s,
        "    \"wins_2lp_vs_rho_28_32b\": {},",
        p1.wins_2lp_vs_rho_28_32b
    )
    .unwrap();
    writeln!(s, "    \"total_28_32b\": {},", p1.total_28_32b).unwrap();
    writeln!(s, "    \"ols_0lp\": {},", fmt_ols(&p1.ols_0lp)).unwrap();
    writeln!(s, "    \"ols_1lp\": {},", fmt_ols(&p1.ols_1lp)).unwrap();
    writeln!(s, "    \"ols_2lp\": {},", fmt_ols(&p1.ols_2lp)).unwrap();
    writeln!(s, "    \"ols_rho\": {}", fmt_ols(&p1.ols_rho)).unwrap();
    writeln!(s, "  }},").unwrap();
    writeln!(s, "  \"panel1_records\": [{}],", p1_recs.join(",")).unwrap();

    // Panel 2
    let p2_ep: Vec<String> = p2.ep_records.iter().map(fmt_ec_rec).collect();
    let p2_kob: Vec<String> = p2.koblitz_records.iter().map(fmt_ec_rec).collect();
    writeln!(s, "  \"panel2_summary\": {{").unwrap();
    writeln!(s, "    \"ep_curves_count\": {},", p2.ep_records.len()).unwrap();
    writeln!(s, "    \"koblitz_curves_count\": {},", p2.koblitz_records.len()).unwrap();
    writeln!(s, "    \"total_solves\": {},", p2.total_solves).unwrap();
    writeln!(s, "    \"verified_solves\": {},", p2.verified_solves).unwrap();
    writeln!(s, "    \"rho_wins_all\": {},", p2.rho_wins_all).unwrap();
    writeln!(s, "    \"curves_total\": {},", p2.curves_total).unwrap();
    writeln!(
        s,
        "    \"mean_percolation_onset_2lp\": {:.6},",
        p2.mean_percolation_onset_2lp
    )
    .unwrap();
    writeln!(
        s,
        "    \"mean_percolation_end_2lp\": {:.6},",
        p2.mean_percolation_end_2lp
    )
    .unwrap();
    writeln!(s, "    \"ep_ols_0lp\": {},", fmt_ols(&p2.ep_ols_0lp)).unwrap();
    writeln!(s, "    \"ep_ols_1lp\": {},", fmt_ols(&p2.ep_ols_1lp)).unwrap();
    writeln!(s, "    \"ep_ols_2lp\": {},", fmt_ols(&p2.ep_ols_2lp)).unwrap();
    writeln!(
        s,
        "    \"ep_ols_2lp_oracle\": {},",
        fmt_ols(&p2.ep_ols_2lp_oracle)
    )
    .unwrap();
    writeln!(s, "    \"ep_ols_rho\": {},", fmt_ols(&p2.ep_ols_rho)).unwrap();
    writeln!(s, "    \"kob_ols_0lp\": {},", fmt_ols(&p2.kob_ols_0lp)).unwrap();
    writeln!(s, "    \"kob_ols_1lp\": {},", fmt_ols(&p2.kob_ols_1lp)).unwrap();
    writeln!(s, "    \"kob_ols_2lp\": {},", fmt_ols(&p2.kob_ols_2lp)).unwrap();
    writeln!(
        s,
        "    \"kob_ols_2lp_oracle\": {},",
        fmt_ols(&p2.kob_ols_2lp_oracle)
    )
    .unwrap();
    writeln!(s, "    \"kob_ols_rho\": {}", fmt_ols(&p2.kob_ols_rho)).unwrap();
    writeln!(s, "  }},").unwrap();
    writeln!(s, "  \"panel2_ep_records\": [{}],", p2_ep.join(",")).unwrap();
    writeln!(s, "  \"panel2_koblitz_records\": [{}],", p2_kob.join(",")).unwrap();

    // Panel 3
    let p3_ep: Vec<String> = p3.ep_records.iter().map(fmt_batch_rec).collect();
    let p3_kob: Vec<String> = p3.koblitz_records.iter().map(fmt_batch_rec).collect();
    let nw = &p3.nwue_control;
    writeln!(s, "  \"panel3_summary\": {{").unwrap();
    writeln!(s, "    \"ep_curves_count\": {},", p3.ep_records.len()).unwrap();
    writeln!(s, "    \"koblitz_curves_count\": {},", p3.koblitz_records.len()).unwrap();
    writeln!(s, "    \"total_target_solves\": {},", p3.total_target_solves).unwrap();
    writeln!(
        s,
        "    \"verified_target_solves\": {},",
        p3.verified_target_solves
    )
    .unwrap();
    writeln!(s, "    \"cells_total\": {},", p3.cells_total).unwrap();
    writeln!(s, "    \"ic_loses_cells\": {},", p3.ic_loses_cells).unwrap();
    writeln!(
        s,
        "    \"par_portfolio_wins_above_floor\": {},",
        p3.par_portfolio_wins_above_floor
    )
    .unwrap();
    writeln!(
        s,
        "    \"seq_portfolio_wins_above_floor\": {},",
        p3.seq_portfolio_wins_above_floor
    )
    .unwrap();
    writeln!(s, "    \"min_par_ratio_all\": {:.6},", p3.min_par_ratio_all).unwrap();
    writeln!(s, "    \"min_seq_ratio_all\": {:.6},", p3.min_seq_ratio_all).unwrap();
    writeln!(
        s,
        "    \"ep_ks_total_slope_mean\": {:.6},",
        p3.ep_ks_total_slope_mean
    )
    .unwrap();
    writeln!(
        s,
        "    \"ep_ks_per_target_slope_mean\": {:.6},",
        p3.ep_ks_per_target_slope_mean
    )
    .unwrap();
    writeln!(
        s,
        "    \"kob_ks_total_slope_mean\": {:.6},",
        p3.kob_ks_total_slope_mean
    )
    .unwrap();
    writeln!(
        s,
        "    \"kob_ks_per_target_slope_mean\": {:.6},",
        p3.kob_ks_per_target_slope_mean
    )
    .unwrap();
    writeln!(
        s,
        "    \"ep_breakeven_l_ols\": {},",
        fmt_ols(&p3.ep_breakeven_l_ols)
    )
    .unwrap();
    writeln!(
        s,
        "    \"min_amgm_product_ratio\": {:.6},",
        p3.min_amgm_product_ratio
    )
    .unwrap();
    writeln!(
        s,
        "    \"nwue_control\": {{\"mean_base\":{:.4},\"t_ic\":{:.4},\"cutoff_t0\":{:.4},\"seq_portfolio_mean\":{:.4},\"seq_ratio\":{:.6},\"speedup_pct\":{:.4}}}",
        nw.mean_base, nw.t_ic, nw.cutoff_t0, nw.seq_portfolio_mean, nw.seq_ratio, nw.speedup_pct
    )
    .unwrap();
    writeln!(s, "  }},").unwrap();
    writeln!(s, "  \"panel3_ep_records\": [{}],", p3_ep.join(",")).unwrap();
    writeln!(s, "  \"panel3_koblitz_records\": [{}]", p3_kob.join(",")).unwrap();
    writeln!(s, "}}").unwrap();
    s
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
            other => panic!("unknown argument {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t0 = Instant::now();
    let seeds_src = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = parse_seeds_json(&seeds_src);

    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg);
    let p3 = run_panel3(&cfg);
    let wall_s = t0.elapsed().as_secs_f64();

    let json = serialize_results(&cfg.study_id, wall_s, &p1, &p2, &p3);
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results.json");

    println!(
        "Wave 60A DONE in {:.3}s | P1 Fp*: {}/{} verified, 1LP={:.2}x 2LP={:.2}x (32b {:.2}x), ols_2lp={:.3} vs rho={:.3}, 28..32b wins={}/{}",
        wall_s,
        p1.verified_solves,
        p1.total_solves,
        p1.mean_trial_speedup_1lp,
        p1.mean_trial_speedup_2lp,
        p1.mean_trial_speedup_2lp_32b,
        p1.ols_2lp.slope,
        p1.ols_rho.slope,
        p1.wins_2lp_vs_rho_28_32b,
        p1.total_28_32b
    );
    println!(
        "  P2 EC LP: {}/{} verified, rho_wins={}/{}, perc_onset={:.3} perc_end={:.3} | Ep ols 0/1/2/2o/rho = {:.3}/{:.3}/{:.3}/{:.3}/{:.3} | Kob = {:.3}/{:.3}/{:.3}/{:.3}/{:.3}",
        p2.verified_solves,
        p2.total_solves,
        p2.rho_wins_all,
        p2.curves_total,
        p2.mean_percolation_onset_2lp,
        p2.mean_percolation_end_2lp,
        p2.ep_ols_0lp.slope,
        p2.ep_ols_1lp.slope,
        p2.ep_ols_2lp.slope,
        p2.ep_ols_2lp_oracle.slope,
        p2.ep_ols_rho.slope,
        p2.kob_ols_0lp.slope,
        p2.kob_ols_1lp.slope,
        p2.kob_ols_2lp.slope,
        p2.kob_ols_2lp_oracle.slope,
        p2.kob_ols_rho.slope
    );
    println!(
        "  P3 Batch/Port: {}/{} verified, ic_loses={}/{}, KS slopes Ep=+{:.3}/{:.3} Kob=+{:.3}/{:.3}, par_wins={} seq_wins={} (min={:.4}/{:.4}), min_amgm={:.2}, NWUE={:.4} ({:.1}% speedup)",
        p3.verified_target_solves,
        p3.total_target_solves,
        p3.ic_loses_cells,
        p3.cells_total,
        p3.ep_ks_total_slope_mean,
        p3.ep_ks_per_target_slope_mean,
        p3.kob_ks_total_slope_mean,
        p3.kob_ks_per_target_slope_mean,
        p3.par_portfolio_wins_above_floor,
        p3.seq_portfolio_wins_above_floor,
        p3.min_par_ratio_all,
        p3.min_seq_ratio_all,
        p3.min_amgm_product_ratio,
        p3.nwue_control.seq_ratio,
        p3.nwue_control.speedup_pct
    );
}
