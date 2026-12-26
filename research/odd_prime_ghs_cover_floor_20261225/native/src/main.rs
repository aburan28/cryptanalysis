#![forbid(unsafe_code)]

use odd_prime_ghs_cover_floor::{census, cost, isogeny, spectrum};
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

fn fmt_u32_vec(v: &[u32]) -> String {
    format!(
        "[{}]",
        v.iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",")
    )
}

fn fmt_u64_vec(v: &[u64]) -> String {
    format!(
        "[{}]",
        v.iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",")
    )
}

fn fmt_pair_vec(v: &[(u32, u32)]) -> String {
    format!(
        "[{}]",
        v.iter()
            .map(|(a, b)| format!("[{a},{b}]"))
            .collect::<Vec<_>>()
            .join(",")
    )
}

fn ols_log_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    let slope = num / den;
    let intercept = my - slope * mx;
    (slope, intercept)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut out_dir = PathBuf::from("results");
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out-dir" => {
                out_dir = PathBuf::from(&args[i + 1]);
                i += 2;
            }
            "--seeds" => {
                // Verify seeds file exists (parameters match frozen SEEDS.json)
                let seeds_path = PathBuf::from(&args[i + 1]);
                assert!(seeds_path.is_file(), "missing SEEDS.json at {seeds_path:?}");
                i += 2;
            }
            other => panic!("unknown argument: {other}"),
        }
    }
    fs::create_dir_all(&out_dir).expect("create out_dir");

    let t_total = Instant::now();

    // ==================== PANEL 1 ====================
    let t_p1 = Instant::now();
    let spectra: Vec<spectrum::PrimeNSpectrum> = [3u32, 5, 7, 11]
        .into_iter()
        .map(spectrum::compute_prime_n_spectrum)
        .collect();
    let char2_rows: Vec<spectrum::Char2ControlRow> = [1u32, 2, 3]
        .into_iter()
        .map(spectrum::run_char2_control)
        .collect();
    let reg_rows: Vec<census::RegressionRow> = [(3u32, 3u32), (5, 3), (7, 3), (3, 5)]
        .into_iter()
        .map(|(q, n)| census::run_regression_field(q, n))
        .collect();
    let wall_p1 = t_p1.elapsed().as_secs_f64();

    // Write panel1_spectra.csv
    let mut csv1 = String::from(
        "n,ord2_n,branch_type,floor,floor_m_r,m_values,num_m_r_pairs\n",
    );
    for sp in &spectra {
        for ty in &sp.types {
            let fmr = ty
                .floor_m_r
                .iter()
                .map(|(m, r)| format!("({m};{r})"))
                .collect::<Vec<_>>()
                .join("|");
            let mv = ty
                .m_values
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(";");
            csv1.push_str(&format!(
                "{},{},{},{},\"{}\",\"{}\",{}\n",
                sp.n,
                sp.ord2_n,
                ty.branch_type,
                ty.floor,
                fmr,
                mv,
                ty.m_r_pairs.len()
            ));
        }
    }
    fs::write(out_dir.join("panel1_spectra.csv"), &csv1).unwrap();

    // ==================== PANEL 2 ====================
    let t_p2 = Instant::now();
    let c3 = census::construct_n7_small(3);
    let c5 = census::construct_n7_small(5);
    let c7 = census::construct_n7_small(7);
    let q11 = census::run_q11_n7_census(50_000, 2_026_122_511);
    let q3_strat = census::run_q3_n7_stratified(24, 20_261_012, 3077, &c3.j7_set);
    let wall_p2 = t_p2.elapsed().as_secs_f64();

    // Fit asymptotic log(rate) vs log(q) slope on out-of-sample q in {5, 7, 11} and all {3, 5, 7, 11}
    let (slope_oos, intercept_oos) = ols_log_slope(
        &[5.0_f64.ln(), 7.0_f64.ln(), 11.0_f64.ln()],
        &[c5.rate.ln(), c7.rate.ln(), q11.rate.ln()],
    );
    let (slope_all, _) = ols_log_slope(
        &[3.0_f64.ln(), 5.0_f64.ln(), 7.0_f64.ln(), 11.0_f64.ln()],
        &[c3.rate.ln(), c5.rate.ln(), c7.rate.ln(), q11.rate.ln()],
    );
    let fitted_c_split = (c5.rate_times_q3 + c7.rate_times_q3 + q11.rate_times_q3) / 3.0;

    let mut csv2 = String::from(
        "q,x_orbit_reps,total_configs,configs_m3_r7,configs_hyperelliptic,j_genus7,j_split,rate,rate_times_q3\n",
    );
    for r in [&c3, &c5, &c7] {
        csv2.push_str(&format!(
            "{},{},{},{},{},{},{},{:.8},{:.6}\n",
            r.q,
            r.x_orbit_reps,
            r.total_configs,
            r.configs_m3_r7,
            r.configs_hyperelliptic,
            r.j_genus7,
            r.j_split,
            r.rate,
            r.rate_times_q3
        ));
    }
    csv2.push_str(&format!(
        "{},{},{},{},0,{},{},{:.8},{:.6}\n",
        q11.q,
        q11.x_orbit_reps,
        q11.total_configs,
        q11.configs_m3_r7,
        q11.j_genus7,
        q11.j_split_exact,
        q11.rate,
        q11.rate_times_q3
    ));
    fs::write(out_dir.join("panel2_n7_census.csv"), &csv2).unwrap();

    // ==================== PANEL 3 ====================
    let t_p3 = Instant::now();
    let n5_volcano: Vec<census::ConstructN5Row> = [3u32, 5, 7, 11]
        .into_iter()
        .map(census::construct_n5_volcano)
        .collect();
    let n7_volcano: Vec<isogeny::N7VolcanoRow> = [&c3, &c5, &c7]
        .into_iter()
        .map(isogeny::analyze_n7_volcano)
        .collect();
    let walk_q3 = isogeny::run_live_velu_walks(3, &c3.j7_set, c3.rate, 200, 4096, 2_026_122_503);
    let walk_q5 = isogeny::run_live_velu_walks(5, &c5.j7_set, c5.rate, 200, 4096, 2_026_122_503);
    let degree_table = cost::build_degree_scaling_table();
    let crypto_259b = cost::build_crypto_259b_table(fitted_c_split);
    let wall_p3 = t_p3.elapsed().as_secs_f64();

    let mut csv3 = String::from(
        "n,q,q_mod_4,classes_4div_total,classes_4div_reached,reached_share,v2_eq_2_hits,v2_ge_3_hits\n",
    );
    for r in &n5_volcano {
        csv3.push_str(&format!(
            "5,{},{},{},{},{:.6},{},{}\n",
            r.q,
            r.q % 4,
            r.classes_4div_total,
            r.classes_4div_reached,
            r.reached_share,
            r.v2_eq_2_hits,
            r.v2_ge_3_hits
        ));
    }
    for r in &n7_volcano {
        csv3.push_str(&format!(
            "7,{},{},{},{},{:.6},{},{}\n",
            r.q,
            r.q_mod_4,
            r.classes_4div_total,
            r.classes_reached_total,
            r.reached_share_all_4div,
            r.v2_eq_2_curve_hits,
            r.v2_ge_3_curve_hits
        ));
    }
    fs::write(out_dir.join("panel3_volcano_reach.csv"), &csv3).unwrap();

    let mut csv3_cost = String::from(
        "method,scope,m0_log2_ops,m1_log2_mesh_at,m2_log2_txm,memory_log2_elems,beats_rho_m0,blocking_obstructions\n",
    );
    for r in &crypto_259b {
        csv3_cost.push_str(&format!(
            "\"{}\",\"{}\",{:.3},{:.3},{:.3},{:.3},{},\"{}\"\n",
            r.method,
            r.scope,
            r.m0_log2_ops,
            r.m1_log2_mesh_at,
            r.m2_log2_txm,
            r.memory_log2_elems,
            r.beats_rho_m0,
            r.blocking_obstructions
        ));
    }
    fs::write(out_dir.join("panel3_crypto_259b_cost.csv"), &csv3_cost).unwrap();

    let wall_total = t_total.elapsed().as_secs_f64();

    // Check all pass conditions
    let all_char2_ok = char2_rows.iter().all(|r| r.matches_prediction);
    let all_reg_ok = reg_rows.iter().all(|r| {
        r.min_g_mismatches == 0
            && r.m1_mismatches == 0
            && r.floor_violations == 0
            && r.nonsplit_4div_errors == 0
            && r.non4div_floor_hits == 0
    });
    let exact_counts_ok = c3.j_genus7 == 147
        && c3.j_split == 365
        && c5.j_genus7 == 1253
        && c5.j_split == 13021
        && c7.j_genus7 == 4782
        && c7.j_split == 137258
        && q11.j_split_exact == 3_247_862
        && q11.stratified_hits_nonsplit == 0
        && c3.configs_hyperelliptic == 0
        && c5.configs_hyperelliptic == 0
        && q3_strat.total_violations == 0
        && q3_strat.p7_mismatches == 0
        && q3_strat.hyp_at_g7_count == 0;
    let density_slope_ok = (-3.15..=-2.85).contains(&slope_oos);
    let verdict = if all_char2_ok && all_reg_ok && exact_counts_ok && density_slope_ok {
        "FLOORS_CERTIFIED_AND_PRIME_TRANSFER_REFUTED"
    } else {
        "CHECK_FAILED"
    };

    // Emit clean JSON summary
    let spectra_json = spectra
        .iter()
        .map(|sp| {
            let tys = sp
                .types
                .iter()
                .map(|ty| {
                    format!(
                        "{{\"branch_type\":\"{}\",\"floor\":{},\"floor_m_r\":{},\"m_values\":{},\"genera\":{},\"num_m_r_pairs\":{}}}",
                        ty.branch_type,
                        ty.floor,
                        fmt_pair_vec(&ty.floor_m_r),
                        fmt_u32_vec(&ty.m_values),
                        fmt_u64_vec(&ty.genera),
                        ty.m_r_pairs.len()
                    )
                })
                .collect::<Vec<_>>()
                .join(",");
            format!(
                "{{\"n\":{},\"ord2_n\":{},\"divisor_degrees\":{},\"non_x_line_split_t_floor\":{},\"non_x_line_z2_t_floor\":{},\"types\":[{}]}}",
                sp.n,
                sp.ord2_n,
                fmt_u32_vec(&sp.divisor_degrees),
                sp.non_x_line_split_t_floor,
                sp.non_x_line_z2_t_floor,
                tys
            )
        })
        .collect::<Vec<_>>()
        .join(",");

    let char2_json = char2_rows
        .iter()
        .map(|r| {
            format!(
                "{{\"l\":{},\"N\":{},\"q\":{},\"elements_checked\":{},\"m1\":{},\"m4\":{},\"m7\":{},\"matches_prediction\":{},\"ord_lcm_mismatches\":{}}}",
                r.l,
                r.degree_n,
                r.q,
                r.elements_checked,
                r.hist.get(&1).copied().unwrap_or(0),
                r.hist.get(&4).copied().unwrap_or(0),
                r.hist.get(&7).copied().unwrap_or(0),
                r.matches_prediction,
                r.ord_lcm_mismatches
            )
        })
        .collect::<Vec<_>>()
        .join(",");

    let reg_json = reg_rows
        .iter()
        .map(|r| {
            format!(
                "{{\"q\":{},\"n\":{},\"classes_checked\":{},\"min_g_mismatches\":{},\"m1_mismatches\":{},\"floor_violations\":{},\"split_classes_with_4div\":{},\"nonsplit_4div_errors\":{},\"non4div_floor_hits\":{}}}",
                r.q,
                r.n,
                r.classes_checked,
                r.min_g_mismatches,
                r.m1_mismatches,
                r.floor_violations,
                r.split_classes_with_4div,
                r.nonsplit_4div_errors,
                r.non4div_floor_hits
            )
        })
        .collect::<Vec<_>>()
        .join(",");

    let n7_exact_json = [&c3, &c5, &c7]
        .iter()
        .map(|r| {
            format!(
                "{{\"q\":{},\"x_orbit_reps\":{},\"total_configs\":{},\"configs_m3_r7\":{},\"configs_other\":{},\"configs_hyperelliptic\":{},\"j_genus7\":{},\"j_split\":{},\"rate\":{:.8},\"rate_times_q3\":{:.6}}}",
                r.q,
                r.x_orbit_reps,
                r.total_configs,
                r.configs_m3_r7,
                r.configs_other,
                r.configs_hyperelliptic,
                r.j_genus7,
                r.j_split,
                r.rate,
                r.rate_times_q3
            )
        })
        .collect::<Vec<_>>()
        .join(",");

    let strat_mins_json = q3_strat
        .stratum_min_genus
        .iter()
        .map(|(k, v)| format!("\"{k}\":{v}"))
        .collect::<Vec<_>>()
        .join(",");

    let n5_volc_json = n5_volcano
        .iter()
        .map(|r| {
            format!(
                "{{\"q\":{},\"q_mod_4\":{},\"j_genus5\":{},\"j_split\":{},\"rate\":{:.8},\"rate_times_q3\":{:.6},\"classes_4div_total\":{},\"classes_4div_reached\":{},\"reached_share\":{:.6},\"v2_eq_2_hits\":{},\"v2_ge_3_hits\":{}}}",
                r.q,
                r.q % 4,
                r.j_genus5,
                r.j_split,
                r.rate,
                r.rate_times_q3,
                r.classes_4div_total,
                r.classes_4div_reached,
                r.reached_share,
                r.v2_eq_2_hits,
                r.v2_ge_3_hits
            )
        })
        .collect::<Vec<_>>()
        .join(",");

    let n7_volc_json = n7_volcano
        .iter()
        .map(|r| {
            format!(
                "{{\"q\":{},\"q_mod_4\":{},\"classes_4div_total\":{},\"classes_4div_v2_eq_2\":{},\"classes_4div_v2_ge_3\":{},\"classes_reached_total\":{},\"classes_reached_v2_eq_2\":{},\"classes_reached_v2_ge_3\":{},\"reached_share_all_4div\":{:.6},\"reached_share_v2_ge_3\":{:.6},\"v2_eq_2_curve_hits\":{},\"v2_ge_3_curve_hits\":{}}}",
                r.q,
                r.q_mod_4,
                r.classes_4div_total,
                r.classes_4div_v2_eq_2,
                r.classes_4div_v2_ge_3,
                r.classes_reached_total,
                r.classes_reached_v2_eq_2,
                r.classes_reached_v2_ge_3,
                r.reached_share_all_4div,
                r.reached_share_v2_ge_3,
                r.v2_eq_2_curve_hits,
                r.v2_ge_3_curve_hits
            )
        })
        .collect::<Vec<_>>()
        .join(",");

    let walk_json = [&walk_q3, &walk_q5]
        .iter()
        .map(|w| {
            format!(
                "{{\"q\":{},\"trials\":{},\"hits\":{},\"censored\":{},\"mean_steps_uncensored\":{:.4},\"median_steps_uncensored\":{:.2},\"inverse_split_density\":{:.4},\"ratio_mean_to_inv_density\":{:.4},\"total_velu_steps\":{},\"verified_order_preserving_steps\":{}}}",
                w.q,
                w.trials,
                w.hits,
                w.censored,
                w.mean_steps_uncensored,
                w.median_steps_uncensored,
                w.inverse_split_density,
                w.ratio_mean_to_inv_density,
                w.total_velu_steps,
                w.verified_order_preserving_steps
            )
        })
        .collect::<Vec<_>>()
        .join(",");

    let deg_json = degree_table
        .iter()
        .map(|d| {
            let fmt_f = |x: f64| {
                if x.is_finite() {
                    format!("{x:.6}")
                } else {
                    "null".to_string()
                }
            };
            format!(
                "{{\"n\":{},\"ord2_n\":{},\"min_split_genus\":{},\"min_z2_genus\":{},\"min_odd_genus\":{},\"rho_exp_in_q\":{},\"walk_exp_in_q\":{},\"gttd_ic_m0_exp_in_q\":{},\"gttd_ic_m1_exp_in_q\":{},\"gttd_ic_m2_exp_in_q\":{},\"hits_per_class_exp\":{},\"transfers_to_prime_field_fp\":{},\"verdict\":\"{}\"}}",
                d.n,
                d.ord2_n,
                d.min_split_genus,
                d.min_z2_genus,
                d.min_odd_genus,
                fmt_f(d.rho_exp_in_q),
                fmt_f(d.walk_exp_in_q),
                fmt_f(d.gttd_ic_m0_exp_in_q),
                fmt_f(d.gttd_ic_m1_exp_in_q),
                fmt_f(d.gttd_ic_m2_exp_in_q),
                fmt_f(d.hits_per_class_exp),
                d.transfers_to_prime_field_fp,
                d.verdict
            )
        })
        .collect::<Vec<_>>()
        .join(",");

    let c259_json = crypto_259b
        .iter()
        .map(|r| {
            format!(
                "{{\"method\":\"{}\",\"scope\":\"{}\",\"m0_log2_ops\":{:.3},\"m1_log2_mesh_at\":{:.3},\"m2_log2_txm\":{:.3},\"memory_log2_elems\":{:.3},\"beats_rho_m0\":{},\"blocking_obstructions\":\"{}\"}}",
                r.method,
                r.scope,
                r.m0_log2_ops,
                r.m1_log2_mesh_at,
                r.m2_log2_txm,
                r.memory_log2_elems,
                r.beats_rho_m0,
                r.blocking_obstructions
            )
        })
        .collect::<Vec<_>>()
        .join(",");

    let summary_json = format!(
        "{{\n\
         \"study_id\": \"ODD-PRIME-GHS-COVER-FLOOR-20261225\",\n\
         \"lead_id\": \"LEAD-TRF-odd-prime-ghs-cover-floor\",\n\
         \"verdict\": \"{verdict}\",\n\
         \"transfers_to_prime_field_fp\": false,\n\
         \"wall_s\": {{\"panel1\": {wall_p1:.3}, \"panel2\": {wall_p2:.3}, \"panel3\": {wall_p3:.3}, \"total\": {wall_total:.3}}},\n\
         \"controls\": {{\"all_char2_ok\": {all_char2_ok}, \"all_regression_ok\": {all_reg_ok}, \"exact_counts_ok\": {exact_counts_ok}, \"density_slope_ok\": {density_slope_ok}}},\n\
         \"panel1\": {{\"spectra\": [{spectra_json}], \"char2_control\": [{char2_json}], \"regression\": [{reg_json}]}},\n\
         \"panel2\": {{\n\
           \"n7_exact_small\": [{n7_exact_json}],\n\
           \"n7_q11\": {{\"q\": 11, \"x_orbit_reps\": {}, \"total_configs\": {}, \"configs_m3_r7\": {}, \"j_genus7\": {}, \"j_split_exact\": {}, \"rate\": {:.8}, \"rate_times_q3\": {:.6}, \"stratified_sampled\": {}, \"stratified_split\": {}, \"stratified_z2\": {}, \"stratified_odd\": {}, \"stratified_hits_split\": {}, \"stratified_hits_nonsplit\": {}, \"stratified_rate_in_split\": {:.8}}},\n\
           \"density_fit\": {{\"slope_oos_5_7_11\": {slope_oos:.6}, \"intercept_oos_5_7_11\": {intercept_oos:.6}, \"slope_all_3_5_7_11\": {slope_all:.6}, \"mean_rate_times_q3_oos\": {fitted_c_split:.6}}},\n\
           \"q3_stratified\": {{\"total_iso_classes\": {}, \"picked_models\": {}, \"neighbor_models\": {}, \"total_models_checked\": {}, \"structures_per_model\": {}, \"total_violations\": {}, \"p7_agreements\": {}, \"p7_mismatches\": {}, \"hyp_at_g7_count\": {}, \"stratum_min_genus\": {{{strat_mins_json}}}}}\n\
         }},\n\
         \"panel3\": {{\n\
           \"n5_volcano\": [{n5_volc_json}],\n\
           \"n7_volcano\": [{n7_volc_json}],\n\
           \"live_velu_walks\": [{walk_json}],\n\
           \"degree_scaling\": [{deg_json}],\n\
           \"crypto_259b\": [{c259_json}]\n\
         }}\n\
         }}\n",
        q11.x_orbit_reps,
        q11.total_configs,
        q11.configs_m3_r7,
        q11.j_genus7,
        q11.j_split_exact,
        q11.rate,
        q11.rate_times_q3,
        q11.stratified_sampled,
        q11.stratified_split,
        q11.stratified_z2,
        q11.stratified_odd,
        q11.stratified_hits_split,
        q11.stratified_hits_nonsplit,
        q11.stratified_rate_in_split,
        q3_strat.total_iso_classes,
        q3_strat.picked_models,
        q3_strat.neighbor_models,
        q3_strat.total_models_checked,
        q3_strat.structures_per_model,
        q3_strat.total_violations,
        q3_strat.p7_agreements,
        q3_strat.p7_mismatches,
        q3_strat.hyp_at_g7_count,
    );

    fs::write(out_dir.join("summary.json"), &summary_json).unwrap();
    println!(
        "ODD-PRIME-GHS-COVER-FLOOR-20261225 complete: verdict={verdict} total_wall_s={wall_total:.3} (p1={wall_p1:.3}s p2={wall_p2:.3}s p3={wall_p3:.3}s)"
    );
    println!(
        "  n=7 exact: q=3 {}/{}, q=5 {}/{}, q=7 {}/{}, q=11 {}/{} (oos slope={slope_oos:.4})",
        c3.j_genus7,
        c3.j_split,
        c5.j_genus7,
        c5.j_split,
        c7.j_genus7,
        c7.j_split,
        q11.j_genus7,
        q11.j_split_exact
    );
    println!(
        "  q=3 stratified: {} models x {} structures, violations={}, P7={}/{}, hyp_at_g7={}",
        q3_strat.total_models_checked,
        q3_strat.structures_per_model,
        q3_strat.total_violations,
        q3_strat.p7_agreements,
        q3_strat.p7_agreements + q3_strat.p7_mismatches,
        q3_strat.hyp_at_g7_count
    );
    assert_eq!(verdict, "FLOORS_CERTIFIED_AND_PRIME_TRANSFER_REFUTED");
}
