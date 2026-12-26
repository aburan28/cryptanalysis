#![forbid(unsafe_code)]

mod bigint;
mod ec_bin;
mod gf2n;
mod panel1;
mod panel2_weil;

use panel1::{run_panel1a, run_panel1b, Panel1ACellResult, Panel1BCurveResult};
use panel2_weil::{run_panel2_census, DimCensusSummary, WeilHit};
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "null".to_string()
    }
}

fn json_vec_i64(v: &[i64]) -> String {
    let items: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", items.join(", "))
}

fn json_vec_str(v: &[String]) -> String {
    let items: Vec<String> = v.iter().map(|x| format!("\"{x}\"")).collect();
    format!("[{}]", items.join(", "))
}

fn hit_to_json(h: &WeilHit) -> String {
    format!(
        "{{\"g\":{},\"modulus\":{},\"h_coeffs\":{},\"p_coeffs\":{},\"point_count_f2\":{},\"is_simple\":{},\"is_ordinary\":{},\"two_rank\":{},\"newton_slopes\":{},\"curve_n_r\":{},\"curve_a_r\":{},\"all_a_r_nonnegative\":{},\"jacobian_sufficiency_claimed\":false,\"kummer_proj_dim\":{},\"abelian_3theta_dim\":{}}}",
        h.g,
        h.modulus,
        json_vec_i64(&h.h_coeffs),
        json_vec_i64(&h.p_coeffs),
        h.point_count_f2,
        h.is_simple,
        h.is_ordinary,
        h.two_rank,
        json_vec_str(&h.newton_slopes),
        json_vec_i64(&h.curve_n_r),
        json_vec_i64(&h.curve_a_r),
        h.all_a_r_nonnegative,
        h.kummer_proj_dim,
        h.abelian_3theta_dim,
    )
}

fn arm_to_json(a: &panel1::ArmMetrics) -> String {
    format!(
        "{{\"arm\":\"{}\",\"trials\":{},\"total_ops\":{},\"raw_hits\":{},\"distinct_relations\":{},\"independent_rank\":{},\"distinct_rel_per_1k\":{},\"indep_rank_per_1k\":{},\"ops_per_distinct_rel\":{}}}",
        a.arm_name,
        a.trials,
        a.total_ops,
        a.raw_hits,
        a.distinct_relations,
        a.independent_rank,
        fmt_f64(a.distinct_rel_per_1k),
        fmt_f64(a.indep_rank_per_1k),
        fmt_f64(a.ops_per_distinct_rel),
    )
}

fn solve_to_json(s: &panel1::SolveSummary) -> String {
    format!(
        "{{\"arm\":\"{}\",\"instances\":{},\"verified_recoveries\":{},\"mean_collection_ops\":{},\"mean_la_ops\":{},\"mean_total_ops\":{},\"mean_targets_needed\":{},\"mean_s_cost\":{},\"matched_rho_s\":{},\"gap_bits_above_rho\":{}}}",
        s.arm_name,
        s.instances,
        s.verified_recoveries,
        fmt_f64(s.mean_collection_ops),
        fmt_f64(s.mean_la_ops),
        fmt_f64(s.mean_total_ops),
        fmt_f64(s.mean_targets_needed),
        fmt_f64(s.mean_s_cost),
        fmt_f64(s.matched_rho_s),
        fmt_f64(s.gap_bits_above_rho),
    )
}

#[allow(clippy::too_many_arguments)]
fn write_summary_json(
    out_dir: &PathBuf,
    p1a: &[Panel1ACellResult],
    p1b: &[Panel1BCurveResult],
    p2: &[DimCensusSummary],
    wall_p1a_s: f64,
    wall_p1b_s: f64,
    wall_p2_s: f64,
    wall_total_s: f64,
) {
    fs::create_dir_all(out_dir).expect("create out_dir");

    // Headline aggregates for Panel 1A.
    let mean_ratio = |m_filter: usize, koblitz: bool, use_full: bool| -> f64 {
        let vals: Vec<f64> = p1a
            .iter()
            .filter(|c| c.m == m_filter && c.is_koblitz == koblitz)
            .map(|c| {
                if use_full {
                    c.ratio_horner_vs_sb_full
                } else {
                    c.ratio_horner_vs_sb_lookup
                }
            })
            .collect();
        vals.iter().sum::<f64>() / (vals.len() as f64)
    };
    let kob_m2_lookup = mean_ratio(2, true, false);
    let ord_m2_lookup = mean_ratio(2, false, false);
    let kob_m3_lookup = mean_ratio(3, true, false);
    let ord_m3_lookup = mean_ratio(3, false, false);
    let kob_m2_full = mean_ratio(2, true, true);
    let kob_m3_full = mean_ratio(3, true, true);
    let cross_m2 = kob_m2_lookup / ord_m2_lookup;
    let cross_m3 = kob_m3_lookup / ord_m3_lookup;

    let p1a_rows: Vec<String> = p1a
        .iter()
        .map(|c| {
            let solves_json: Vec<String> = c.solves.iter().map(solve_to_json).collect();
            format!(
                "    {{\"n\":{},\"m\":{},\"curve\":\"{}\",\"is_koblitz\":{},\"r\":{},\"fb_size\":{},\"subspace_dim\":{},\"plain\":{},\"sb_lookup\":{},\"horner\":{},\"ratio_horner_vs_sb_lookup\":{},\"ratio_horner_vs_sb_lookup_ci\":[{},{}],\"ratio_horner_vs_sb_full\":{},\"ratio_horner_vs_sb_full_ci\":[{},{}],\"ratio_plain_vs_horner\":{},\"solves\":[{}]}}",
                c.n,
                c.m,
                c.curve_name,
                c.is_koblitz,
                c.r,
                c.fb_size,
                c.subspace_dim,
                arm_to_json(&c.plain),
                arm_to_json(&c.sb_lookup),
                arm_to_json(&c.horner),
                fmt_f64(c.ratio_horner_vs_sb_lookup),
                fmt_f64(c.ratio_horner_vs_sb_lookup_ci.0),
                fmt_f64(c.ratio_horner_vs_sb_lookup_ci.1),
                fmt_f64(c.ratio_horner_vs_sb_full),
                fmt_f64(c.ratio_horner_vs_sb_full_ci.0),
                fmt_f64(c.ratio_horner_vs_sb_full_ci.1),
                fmt_f64(c.ratio_plain_vs_horner),
                solves_json.join(","),
            )
        })
        .collect();

    let p1b_rows: Vec<String> = p1b
        .iter()
        .map(|c| {
            format!(
                "    {{\"n\":{},\"curve\":\"{}\",\"r\":{},\"ball_size_x\":{},\"stable_fb_size\":{},\"stable_orbit_count\":{},\"stable_is_frob_stable\":{},\"random_bases_count\":{},\"random_mean_fb_size\":{},\"stable_exact_p_sys\":{},\"random_mean_exact_p_sys\":{},\"p_sys_ratio_stable_over_random\":{},\"stable_raw_yield_per_1k\":{},\"random_mean_raw_yield_per_1k\":{},\"stable_orbit_repeat_rate\":{},\"random_mean_orbit_repeat_rate\":{},\"stable_unfolded_indep_per_1k\":{},\"random_mean_indep_per_1k\":{},\"stable_unfolded_solve_ops\":{},\"stable_unfolded_targets_needed\":{},\"stable_orbit_folded_solve_ops\":{},\"stable_orbit_folded_targets_needed\":{},\"random_mean_solve_ops\":{},\"random_mean_targets_needed\":{},\"log2_stable_unfolded_over_random_ops\":{},\"log2_stable_unfolded_over_random_ci\":[{},{}],\"stable_unfolded_gap_bits_rho\":{},\"random_gap_bits_rho\":{},\"all_solves_verified\":{}}}",
                c.n,
                c.curve_name,
                c.r,
                c.ball_size_x,
                c.stable_fb_size,
                c.stable_orbit_count,
                c.stable_is_frob_stable,
                c.random_bases_count,
                fmt_f64(c.random_mean_fb_size),
                fmt_f64(c.stable_exact_p_sys),
                fmt_f64(c.random_mean_exact_p_sys),
                fmt_f64(c.p_sys_ratio_stable_over_random),
                fmt_f64(c.stable_raw_yield_per_1k),
                fmt_f64(c.random_mean_raw_yield_per_1k),
                fmt_f64(c.stable_orbit_repeat_rate),
                fmt_f64(c.random_mean_orbit_repeat_rate),
                fmt_f64(c.stable_unfolded_indep_per_1k),
                fmt_f64(c.random_mean_indep_per_1k),
                fmt_f64(c.stable_unfolded_solve_ops),
                fmt_f64(c.stable_unfolded_targets_needed),
                fmt_f64(c.stable_orbit_folded_solve_ops),
                fmt_f64(c.stable_orbit_folded_targets_needed),
                fmt_f64(c.random_mean_solve_ops),
                fmt_f64(c.random_mean_targets_needed),
                fmt_f64(c.log2_stable_unfolded_over_random_ops),
                fmt_f64(c.log2_stable_unfolded_over_random_ci.0),
                fmt_f64(c.log2_stable_unfolded_over_random_ci.1),
                fmt_f64(c.stable_unfolded_gap_bits_rho),
                fmt_f64(c.random_gap_bits_rho),
                c.all_solves_verified,
            )
        })
        .collect();

    let p2_rows: Vec<String> = p2
        .iter()
        .map(|d| {
            format!(
                "    {{\"g\":{},\"pell_ceiling\":{},\"exact_candidates_tested\":{},\"bigint_fallbacks\":{},\"ambiguous_count\":{},\"unfiltered_count\":{},\"lmfdb_expected\":{},\"lmfdb_match\":{},\"mod1_count\":{},\"mod5_count\":{},\"mod19_count\":{},\"mod131_count\":{},\"mod131_simple_ordinary\":{},\"mod131_simple_ordinary_ar_nonneg\":{},\"mod163_count\":{},\"mod163_simple_ordinary\":{},\"mod163_simple_ordinary_ar_nonneg\":{}}}",
                d.g,
                d.pell_ceiling,
                d.exact_candidates_tested,
                d.bigint_fallbacks,
                d.ambiguous_count,
                d.unfiltered_count,
                d.lmfdb_expected,
                d.lmfdb_match,
                d.mod1_count,
                d.mod5_count,
                d.mod19_count,
                d.mod131_hits.len(),
                d.mod131_simple_ordinary,
                d.mod131_simple_ordinary_ar_nonneg,
                d.mod163_hits.len(),
                d.mod163_simple_ordinary,
                d.mod163_simple_ordinary_ar_nonneg,
            )
        })
        .collect();

    let summary_json = format!(
        "{{\n  \"schema\": \"wave49d.summary/v1\",\n  \"transfers_to_prime_field_fp\": false,\n  \"wall_s\": {{\"panel1a\": {}, \"panel1b\": {}, \"panel2\": {}, \"total\": {}}},\n  \"headlines\": {{\n    \"koblitz_m2_horner_vs_sb_lookup\": {},\n    \"ordinary_m2_horner_vs_sb_lookup\": {},\n    \"cross_curve_m2_ratio\": {},\n    \"koblitz_m3_horner_vs_sb_lookup\": {},\n    \"ordinary_m3_horner_vs_sb_lookup\": {},\n    \"cross_curve_m3_ratio\": {},\n    \"koblitz_m2_horner_vs_sb_full\": {},\n    \"koblitz_m3_horner_vs_sb_full\": {},\n    \"weil_g5_unfiltered\": {},\n    \"weil_g5_mod131\": {},\n    \"weil_g5_mod163\": {},\n    \"weil_g6_unfiltered\": {},\n    \"weil_g6_mod131\": {},\n    \"weil_g6_mod163\": {}\n  }},\n  \"panel1a\": [\n{}\n  ],\n  \"panel1b\": [\n{}\n  ],\n  \"panel2_census\": [\n{}\n  ]\n}}\n",
        fmt_f64(wall_p1a_s),
        fmt_f64(wall_p1b_s),
        fmt_f64(wall_p2_s),
        fmt_f64(wall_total_s),
        fmt_f64(kob_m2_lookup),
        fmt_f64(ord_m2_lookup),
        fmt_f64(cross_m2),
        fmt_f64(kob_m3_lookup),
        fmt_f64(ord_m3_lookup),
        fmt_f64(cross_m3),
        fmt_f64(kob_m2_full),
        fmt_f64(kob_m3_full),
        p2[4].unfiltered_count,
        p2[4].mod131_hits.len(),
        p2[4].mod163_hits.len(),
        p2[5].unfiltered_count,
        p2[5].mod131_hits.len(),
        p2[5].mod163_hits.len(),
        p1a_rows.join(",\n"),
        p1b_rows.join(",\n"),
        p2_rows.join(",\n"),
    );

    fs::write(out_dir.join("summary.json"), summary_json).expect("write summary.json");

    // Write detailed Weil hit lists for 131 and 163 (all g = 1..6).
    let mut hits_131 = Vec::new();
    let mut hits_163 = Vec::new();
    for d in p2 {
        for h in &d.mod131_hits {
            hits_131.push(format!("  {}", hit_to_json(h)));
        }
        for h in &d.mod163_hits {
            hits_163.push(format!("  {}", hit_to_json(h)));
        }
    }
    fs::write(
        out_dir.join("weil_hits_131.json"),
        format!("[\n{}\n]\n", hits_131.join(",\n")),
    )
    .expect("write weil_hits_131.json");
    fs::write(
        out_dir.join("weil_hits_163.json"),
        format!("[\n{}\n]\n", hits_163.join(",\n")),
    )
    .expect("write weil_hits_163.json");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_dir = PathBuf::from("results");
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--out-dir" => {
                i += 1;
                out_dir = PathBuf::from(&args[i]);
            }
            "--seeds" => {
                // Verify seeds file exists (parameters are compiled in sync with frozen SEEDS.json).
                i += 1;
                assert!(
                    PathBuf::from(&args[i]).is_file(),
                    "Missing SEEDS.json at {}",
                    args[i]
                );
            }
            _ => {}
        }
        i += 1;
    }

    let t_start = Instant::now();

    let t1a = Instant::now();
    let p1a = run_panel1a();
    let wall_p1a = t1a.elapsed().as_secs_f64();

    let t1b = Instant::now();
    let p1b = run_panel1b();
    let wall_p1b = t1b.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let p2 = run_panel2_census();
    let wall_p2 = t2.elapsed().as_secs_f64();

    let wall_total = t_start.elapsed().as_secs_f64();
    write_summary_json(
        &out_dir, &p1a, &p1b, &p2, wall_p1a, wall_p1b, wall_p2, wall_total,
    );

    println!(
        "Wave 49D complete in {:.3}s (P1A={:.3}s, P1B={:.3}s, P2={:.3}s) -> {}",
        wall_total,
        wall_p1a,
        wall_p1b,
        wall_p2,
        out_dir.display()
    );
    for d in &p2 {
        println!(
            "  Weil g={}: unfiltered={} (LMFDB={} ok={}) | mod131={} (simple+ord={} ar>=0={}) | mod163={} (simple+ord={} ar>=0={}) | tests={} fallbacks={}",
            d.g,
            d.unfiltered_count,
            d.lmfdb_expected,
            d.lmfdb_match,
            d.mod131_hits.len(),
            d.mod131_simple_ordinary,
            d.mod131_simple_ordinary_ar_nonneg,
            d.mod163_hits.len(),
            d.mod163_simple_ordinary,
            d.mod163_simple_ordinary_ar_nonneg,
            d.exact_candidates_tested,
            d.bigint_fallbacks
        );
    }
}
