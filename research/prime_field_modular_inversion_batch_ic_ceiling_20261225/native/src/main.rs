#![forbid(unsafe_code)]

use prime_batch_ic_ceiling::{
    compute_crossover_row, fit_ols, generate_prime_order_curve, run_panel1_parity,
    solve_engineered_ic_m2, solve_engineered_ic_m3, solve_engineered_rho_batch64_neg,
    solve_naive_ic_m2, solve_naive_rho_affine, Curve, CrossoverRow, OlsFit, Panel1Config, Point,
    SolveReport, SplitMix64,
};
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

// Minimal zero-dependency parser for our deterministic SEEDS.json manifest
fn extract_u64(text: &str, key: &str) -> u64 {
    let pat = format!("\"{}\":", key);
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {}", key))
        + pat.len();
    let rest = text[pos..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().expect("parse u64")
}

fn extract_f64(text: &str, key: &str) -> f64 {
    let pat = format!("\"{}\":", key);
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {}", key))
        + pat.len();
    let rest = text[pos..].trim_start();
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(rest.len());
    rest[..end].parse::<f64>().expect("parse f64")
}

fn extract_u32_array(text: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{}\":", key);
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing array key {}", key))
        + pat.len();
    let start = text[pos..].find('[').expect("array [") + pos + 1;
    let end = text[start..].find(']').expect("array ]") + start;
    text[start..end]
        .split(',')
        .filter(|s| !s.trim().is_empty())
        .map(|s| s.trim().parse::<u32>().expect("parse u32 elem"))
        .collect()
}

fn extract_f64_array(text: &str, key: &str) -> Vec<f64> {
    let pat = format!("\"{}\":", key);
    let pos = text
        .find(&pat)
        .unwrap_or_else(|| panic!("missing array key {}", key))
        + pat.len();
    let start = text[pos..].find('[').expect("array [") + pos + 1;
    let end = text[start..].find(']').expect("array ]") + start;
    text[start..end]
        .split(',')
        .filter(|s| !s.trim().is_empty())
        .map(|s| s.trim().parse::<f64>().expect("parse f64 elem"))
        .collect()
}

struct CurveAgg {
    bits: u32,
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    log2_n: f64,
    is_shootout: bool,
    reports: Vec<(&'static str, AggStats)>,
}

#[derive(Clone, Debug)]
struct AggStats {
    solves: usize,
    verified: usize,
    mean_fmul: f64,
    mean_finv: f64,
    mean_ops30: f64,
    mean_wall_us: f64,
    max_peak_ram: usize,
    mean_steps_or_trials: f64,
    mean_fb_size: f64,
    mean_full_rels: f64,
    mean_lp1_merges: f64,
    mean_core_rows: f64,
    mean_core_cols: f64,
    mean_la_fmul: f64,
}

fn aggregate(reps: &[SolveReport]) -> AggStats {
    let k = reps.len() as f64;
    AggStats {
        solves: reps.len(),
        verified: reps.iter().filter(|r| r.verified).count(),
        mean_fmul: reps.iter().map(|r| r.fmul as f64).sum::<f64>() / k,
        mean_finv: reps.iter().map(|r| r.finv as f64).sum::<f64>() / k,
        mean_ops30: reps.iter().map(|r| r.ops30 as f64).sum::<f64>() / k,
        mean_wall_us: reps.iter().map(|r| r.wall_us).sum::<f64>() / k,
        max_peak_ram: reps.iter().map(|r| r.peak_ram_bytes).max().unwrap_or(0),
        mean_steps_or_trials: reps.iter().map(|r| r.steps_or_trials as f64).sum::<f64>() / k,
        mean_fb_size: reps.iter().map(|r| r.fb_size as f64).sum::<f64>() / k,
        mean_full_rels: reps.iter().map(|r| r.full_relations as f64).sum::<f64>() / k,
        mean_lp1_merges: reps.iter().map(|r| r.lp1_merges as f64).sum::<f64>() / k,
        mean_core_rows: reps.iter().map(|r| r.core_rows as f64).sum::<f64>() / k,
        mean_core_cols: reps.iter().map(|r| r.core_cols as f64).sum::<f64>() / k,
        mean_la_fmul: reps.iter().map(|r| r.la_fmul as f64).sum::<f64>() / k,
    }
}

fn format_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"n_points\": {}}}",
        f.slope, f.intercept, f.r2, f.ci95_low, f.ci95_high, f.n_points
    )
}

fn find_stat<'a>(c: &'a CurveAgg, name: &str) -> &'a AggStats {
    &c.reports
        .iter()
        .find(|(n, _)| *n == name)
        .expect("missing solver stat")
        .1
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = PathBuf::from("SEEDS.json");
    let mut out_path = PathBuf::from("out/results.json");
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = PathBuf::from(&args[i]);
            }
            "--out" => {
                i += 1;
                out_path = PathBuf::from(&args[i]);
            }
            other => panic!("unknown arg: {}", other),
        }
        i += 1;
    }

    let t_total = Instant::now();
    let seeds_txt = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let s_p1_curves = extract_u64(&seeds_txt, "panel1_arith_curves");
    let s_p1_ops = extract_u64(&seeds_txt, "panel1_arith_ops");
    let s_p1_batch = extract_u64(&seeds_txt, "panel1_batch_inv");
    let s_p2_shoot = extract_u64(&seeds_txt, "panel2_shootout_curves");
    let s_p2_rho_ext = extract_u64(&seeds_txt, "panel2_rho_scale_curves");
    let s_p2_targets = extract_u64(&seeds_txt, "panel2_target_scalars");
    let s_p2_ic_walks = extract_u64(&seeds_txt, "panel2_ic_walks");
    let s_p2_rho_walks = extract_u64(&seeds_txt, "panel2_rho_walks");
    let s_p2_wied = extract_u64(&seeds_txt, "panel2_wiedemann");

    let p1_bits = extract_u32_array(&seeds_txt, "curve_bits");
    let p1_field_ops = extract_u64(&seeds_txt, "field_ops_per_curve") as usize;
    let p1_curve_ops = extract_u64(&seeds_txt, "curve_ops_per_curve") as usize;
    let p1_batch_sizes: Vec<usize> = extract_u32_array(&seeds_txt, "batch_sizes")
        .into_iter()
        .map(|x| x as usize)
        .collect();
    let p1_batch_trials = extract_u64(&seeds_txt, "batch_inv_trials_per_size") as usize;
    let p1_timing_repeats = extract_u64(&seeds_txt, "batch_timing_repeats") as usize;

    let p2_shoot_bits = extract_u32_array(&seeds_txt, "panel2_shootout_bits");
    let p2_rho_extra_bits = extract_u32_array(&seeds_txt, "panel2_rho_extra_bits");
    let targets_per_curve = extract_u64(&seeds_txt, "targets_per_curve") as usize;
    let ic_m2_naive_scale = extract_f64(&seeds_txt, "ic_m2_naive_fb_scale");
    let ic_m2_eng_scale = extract_f64(&seeds_txt, "ic_m2_eng_fb_scale");
    let ic_m2_lp1_ratio = extract_f64(&seeds_txt, "ic_m2_eng_lp1_ratio");
    let ic_m3_eng_scale = extract_f64(&seeds_txt, "ic_m3_eng_fb_scale");

    let k_factors = extract_f64_array(&seeds_txt, "speedup_factors_k");

    // ------------------------------------------------------------------------
    // Panel 1: Exact Montgomery REDC + B-way Batch Inversion Parity & Speedup
    // ------------------------------------------------------------------------
    let mut rng_p1_c = SplitMix64::new(s_p1_curves);
    let mut rng_p1_o = SplitMix64::new(s_p1_ops);
    let mut rng_p1_b = SplitMix64::new(s_p1_batch);
    let p1_cfg = Panel1Config {
        curve_bits: &p1_bits,
        field_ops_per_curve: p1_field_ops,
        curve_ops_per_curve: p1_curve_ops,
        batch_sizes: &p1_batch_sizes,
        batch_trials_per_size: p1_batch_trials,
        timing_repeats: p1_timing_repeats,
    };
    let panel1 = run_panel1_parity(&p1_cfg, &mut rng_p1_c, &mut rng_p1_o, &mut rng_p1_b);

    // ------------------------------------------------------------------------
    // Panel 2: Apples-to-Apples 5-Solver Shootout (12..20b) + Rho Scale (22..24b)
    // ------------------------------------------------------------------------
    let mut rng_shoot_c = SplitMix64::new(s_p2_shoot);
    let mut rng_ext_c = SplitMix64::new(s_p2_rho_ext);
    let mut rng_targets = SplitMix64::new(s_p2_targets);
    let mut rng_ic = SplitMix64::new(s_p2_ic_walks);
    let mut rng_rho = SplitMix64::new(s_p2_rho_walks);
    let mut rng_wied = SplitMix64::new(s_p2_wied);

    let mut all_curves: Vec<(u32, bool, Curve)> = Vec::new();
    for &b in &p2_shoot_bits {
        all_curves.push((b, true, generate_prime_order_curve(b, &mut rng_shoot_c)));
    }
    for &b in &p2_rho_extra_bits {
        all_curves.push((b, false, generate_prime_order_curve(b, &mut rng_ext_c)));
    }

    let mut curve_aggs: Vec<CurveAgg> = Vec::with_capacity(all_curves.len());
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;

    for (bits, is_shootout, curve) in &all_curves {
        let g = Point::Affine(curve.gen.0, curve.gen.1);
        let mut targets = Vec::with_capacity(targets_per_curve);
        for _ in 0..targets_per_curve {
            let k_sec = rng_targets.gen_nonzero(curve.order);
            targets.push((k_sec, curve.scalar_mul_std(k_sec, g)));
        }

        let mut reports: Vec<(&'static str, AggStats)> = Vec::new();
        if *is_shootout {
            let mut r_naive_ic = Vec::with_capacity(targets_per_curve);
            let mut r_eng_ic2 = Vec::with_capacity(targets_per_curve);
            let mut r_eng_ic3 = Vec::with_capacity(targets_per_curve);
            let mut r_naive_rho = Vec::with_capacity(targets_per_curve);
            let mut r_eng_rho = Vec::with_capacity(targets_per_curve);

            for &(k_sec, q_pt) in &targets {
                let s1 = solve_naive_ic_m2(curve, q_pt, ic_m2_naive_scale, &mut rng_ic);
                assert!(s1.verified && s1.recovered_k == k_sec);
                let s2 = solve_engineered_ic_m2(
                    curve,
                    q_pt,
                    ic_m2_eng_scale,
                    ic_m2_lp1_ratio,
                    &mut rng_ic,
                    &mut rng_wied,
                );
                assert!(s2.verified && s2.recovered_k == k_sec);
                let s3 = solve_engineered_ic_m3(
                    curve,
                    q_pt,
                    ic_m3_eng_scale,
                    &mut rng_ic,
                    &mut rng_wied,
                );
                assert!(s3.verified && s3.recovered_k == k_sec);
                let s4 = solve_naive_rho_affine(curve, q_pt, &mut rng_rho);
                assert!(s4.verified && s4.recovered_k == k_sec);
                let s5 = solve_engineered_rho_batch64_neg(curve, q_pt, *bits, &mut rng_rho);
                assert!(s5.verified && s5.recovered_k == k_sec);

                r_naive_ic.push(s1);
                r_eng_ic2.push(s2);
                r_eng_ic3.push(s3);
                r_naive_rho.push(s4);
                r_eng_rho.push(s5);
                total_solves += 5;
                total_verified += 5;
            }

            reports.push(("naive_ic_m2", aggregate(&r_naive_ic)));
            reports.push(("engineered_ic_m2", aggregate(&r_eng_ic2)));
            reports.push(("engineered_ic_m3", aggregate(&r_eng_ic3)));
            reports.push(("naive_rho_affine", aggregate(&r_naive_rho)));
            reports.push(("engineered_rho_batch64_neg", aggregate(&r_eng_rho)));
        } else {
            let mut r_naive_rho = Vec::with_capacity(targets_per_curve);
            let mut r_eng_rho = Vec::with_capacity(targets_per_curve);
            for &(k_sec, q_pt) in &targets {
                let s4 = solve_naive_rho_affine(curve, q_pt, &mut rng_rho);
                assert!(s4.verified && s4.recovered_k == k_sec);
                let s5 = solve_engineered_rho_batch64_neg(curve, q_pt, *bits, &mut rng_rho);
                assert!(s5.verified && s5.recovered_k == k_sec);
                r_naive_rho.push(s4);
                r_eng_rho.push(s5);
                total_solves += 2;
                total_verified += 2;
            }
            reports.push(("naive_rho_affine", aggregate(&r_naive_rho)));
            reports.push(("engineered_rho_batch64_neg", aggregate(&r_eng_rho)));
        }

        curve_aggs.push(CurveAgg {
            bits: *bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            order: curve.order,
            log2_n: (curve.order as f64).log2(),
            is_shootout: *is_shootout,
            reports,
        });
    }

    // OLS scaling fits across shootout curves (12..20b) for IC, and across ALL curves (12..24b) for Rho
    let shoot_curves: Vec<&CurveAgg> = curve_aggs.iter().filter(|c| c.is_shootout).collect();
    let fit_solver = |curves: &[&CurveAgg], name: &str| -> (OlsFit, OlsFit, OlsFit) {
        let xs: Vec<f64> = curves.iter().map(|c| c.log2_n).collect();
        let y_fmul: Vec<f64> = curves
            .iter()
            .map(|c| find_stat(c, name).mean_fmul.log2())
            .collect();
        let y_ops30: Vec<f64> = curves
            .iter()
            .map(|c| find_stat(c, name).mean_ops30.log2())
            .collect();
        let y_wall: Vec<f64> = curves
            .iter()
            .map(|c| find_stat(c, name).mean_wall_us.log2())
            .collect();
        (
            fit_ols(&xs, &y_fmul),
            fit_ols(&xs, &y_ops30),
            fit_ols(&xs, &y_wall),
        )
    };

    let all_refs: Vec<&CurveAgg> = curve_aggs.iter().collect();
    let shoot_asymp: Vec<&CurveAgg> = shoot_curves.iter().copied().filter(|c| c.bits >= 16).collect();
    let all_asymp: Vec<&CurveAgg> = curve_aggs.iter().filter(|c| c.bits >= 16).collect();
    let ols_naive_ic2 = fit_solver(&shoot_curves, "naive_ic_m2");
    let ols_eng_ic2 = fit_solver(&shoot_curves, "engineered_ic_m2");
    let ols_eng_ic3 = fit_solver(&shoot_curves, "engineered_ic_m3");
    let ols_naive_rho_all = fit_solver(&all_refs, "naive_rho_affine");
    let ols_eng_rho_all = fit_solver(&all_refs, "engineered_rho_batch64_neg");

    let ols_naive_ic2_a = fit_solver(&shoot_asymp, "naive_ic_m2");
    let ols_eng_ic2_a = fit_solver(&shoot_asymp, "engineered_ic_m2");
    let ols_eng_ic3_a = fit_solver(&shoot_asymp, "engineered_ic_m3");
    let ols_naive_rho_a = fit_solver(&all_asymp, "naive_rho_affine");
    let ols_eng_rho_a = fit_solver(&all_asymp, "engineered_rho_batch64_neg");

    // Headline 18b & 20b ratios
    let mean_ratio_at_bits = |bits_lo: u32, bits_hi: u32, num_s: &str, den_s: &str, kind: &str| -> f64 {
        let vals: Vec<f64> = curve_aggs
            .iter()
            .filter(|c| c.bits >= bits_lo && c.bits <= bits_hi && c.reports.iter().any(|(n, _)| *n == num_s))
            .map(|c| {
                let a = find_stat(c, num_s);
                let b = find_stat(c, den_s);
                match kind {
                    "ops30" => a.mean_ops30 / b.mean_ops30,
                    "fmul" => a.mean_fmul / b.mean_fmul,
                    "finv" => a.mean_finv / b.mean_finv,
                    "wall" => a.mean_wall_us / b.mean_wall_us,
                    _ => unreachable!(),
                }
            })
            .collect();
        vals.iter().sum::<f64>() / vals.len() as f64
    };

    let ic2_speedup_ops30_18_20 = mean_ratio_at_bits(18, 20, "naive_ic_m2", "engineered_ic_m2", "ops30");
    let ic2_speedup_finv_18_20 = mean_ratio_at_bits(18, 20, "naive_ic_m2", "engineered_ic_m2", "finv");
    let ic2_speedup_wall_18_20 = mean_ratio_at_bits(18, 20, "naive_ic_m2", "engineered_ic_m2", "wall");
    let rho_speedup_ops30_16_24 = mean_ratio_at_bits(16, 24, "naive_rho_affine", "engineered_rho_batch64_neg", "ops30");
    let rho_speedup_wall_16_24 = mean_ratio_at_bits(16, 24, "naive_rho_affine", "engineered_rho_batch64_neg", "wall");
    let gap_ic2_vs_rho_ops30_20b = mean_ratio_at_bits(20, 20, "engineered_ic_m2", "engineered_rho_batch64_neg", "ops30");
    let gap_ic2_vs_rho_fmul_20b = mean_ratio_at_bits(20, 20, "engineered_ic_m2", "engineered_rho_batch64_neg", "fmul");
    let gap_ic2_vs_rho_wall_20b = mean_ratio_at_bits(20, 20, "engineered_ic_m2", "engineered_rho_batch64_neg", "wall");
    let gap_ic3_vs_rho_ops30_20b = mean_ratio_at_bits(20, 20, "engineered_ic_m3", "engineered_rho_batch64_neg", "ops30");
    let gap_ic3_vs_rho_fmul_20b = mean_ratio_at_bits(20, 20, "engineered_ic_m3", "engineered_rho_batch64_neg", "fmul");
    let gap_ic3_vs_rho_wall_20b = mean_ratio_at_bits(20, 20, "engineered_ic_m3", "engineered_rho_batch64_neg", "wall");
    let gap_ic2_vs_rho_ops30_18b = mean_ratio_at_bits(18, 18, "engineered_ic_m2", "engineered_rho_batch64_neg", "ops30");
    let gap_ic3_vs_rho_ops30_18b = mean_ratio_at_bits(18, 18, "engineered_ic_m3", "engineered_rho_batch64_neg", "ops30");

    let max_rho_eng_ram = curve_aggs
        .iter()
        .map(|c| find_stat(c, "engineered_rho_batch64_neg").max_peak_ram)
        .max()
        .unwrap_or(0);
    let min_rho_eng_ram = curve_aggs
        .iter()
        .map(|c| find_stat(c, "engineered_rho_batch64_neg").max_peak_ram)
        .min()
        .unwrap_or(0);

    // ------------------------------------------------------------------------
    // Panel 3: Calibrated Constant-vs-Exponent Crossover Ceiling (16..256b)
    // ------------------------------------------------------------------------
    // Calibrate C_rho = mean(ops30 / N^{1/2}) on 16..24b
    let c_rho_ops30: f64 = {
        let vs: Vec<f64> = curve_aggs
            .iter()
            .filter(|c| c.bits >= 16)
            .map(|c| find_stat(c, "engineered_rho_batch64_neg").mean_ops30 / (c.order as f64).powf(0.5))
            .collect();
        vs.iter().sum::<f64>() / vs.len() as f64
    };
    let c_rho_fmul: f64 = {
        let vs: Vec<f64> = curve_aggs
            .iter()
            .filter(|c| c.bits >= 16)
            .map(|c| find_stat(c, "engineered_rho_batch64_neg").mean_fmul / (c.order as f64).powf(0.5))
            .collect();
        vs.iter().sum::<f64>() / vs.len() as f64
    };
    // Calibrate C_ic2 = mean(ops30 / N^{2/3}) on 16..20b
    let c_ic2_ops30: f64 = {
        let vs: Vec<f64> = shoot_curves
            .iter()
            .filter(|c| c.bits >= 16)
            .map(|c| find_stat(c, "engineered_ic_m2").mean_ops30 / (c.order as f64).powf(2.0 / 3.0))
            .collect();
        vs.iter().sum::<f64>() / vs.len() as f64
    };
    // Calibrate C_ic3 = mean(ops30 / N^{3/4}) on 16..20b
    let c_ic3_ops30: f64 = {
        let vs: Vec<f64> = shoot_curves
            .iter()
            .filter(|c| c.bits >= 16)
            .map(|c| find_stat(c, "engineered_ic_m3").mean_ops30 / (c.order as f64).powf(0.75))
            .collect();
        vs.iter().sum::<f64>() / vs.len() as f64
    };

    let mut crossover_rows: Vec<CrossoverRow> = Vec::new();
    for &k_val in &k_factors {
        crossover_rows.push(compute_crossover_row(
            "engineered_ic_m2_ideal_2_3",
            2.0 / 3.0,
            c_ic2_ops30,
            c_rho_ops30,
            k_val,
        ));
        crossover_rows.push(compute_crossover_row(
            "engineered_ic_m3_ideal_3_4",
            0.75,
            c_ic3_ops30,
            c_rho_ops30,
            k_val,
        ));
        crossover_rows.push(compute_crossover_row(
            "ic_empirical_4_5",
            0.80,
            c_ic3_ops30,
            c_rho_ops30,
            k_val,
        ));
    }

    let total_wall_s = t_total.elapsed().as_secs_f64();

    // ------------------------------------------------------------------------
    // Emit Complete Structured JSON
    // ------------------------------------------------------------------------
    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-MODULAR-INVERSION-BATCH-IC-CEILING-20261225\",\n");
    json.push_str(&format!("  \"total_wall_s\": {:.6},\n", total_wall_s));

    // Panel 1
    json.push_str("  \"panel1\": {\n");
    json.push_str(&format!("    \"curves_tested\": {},\n", panel1.curves_tested));
    json.push_str(&format!("    \"field_ops_tested\": {},\n", panel1.field_ops_tested));
    json.push_str(&format!("    \"field_ops_matched\": {},\n", panel1.field_ops_matched));
    json.push_str(&format!("    \"curve_ops_tested\": {},\n", panel1.curve_ops_tested));
    json.push_str(&format!("    \"curve_ops_matched\": {},\n", panel1.curve_ops_matched));
    json.push_str("    \"batch_rows\": [\n");
    for (idx, r) in panel1.batch_rows.iter().enumerate() {
        let comma = if idx + 1 < panel1.batch_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"batch_size\": {}, \"total_inversions\": {}, \"parity_matches\": {}, \"exact_formula_matches\": {}, \"fmul_per_inv\": {:.6}, \"finv_per_inv\": {:.6}, \"ops30_per_inv\": {:.6}, \"ns_per_inv_mont\": {:.4}, \"ns_per_inv_naive\": {:.4}, \"wall_speedup_vs_naive\": {:.4}}}{}\n",
            r.batch_size, r.total_inversions, r.parity_matches, r.exact_formula_matches,
            r.fmul_per_inv, r.finv_per_inv, r.ops30_per_inv,
            r.ns_per_inv_mont, r.ns_per_inv_naive, r.wall_speedup_vs_naive, comma
        ));
    }
    json.push_str("    ]\n  },\n");

    // Panel 2 summary
    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!("    \"shootout_curves\": {},\n", shoot_curves.len()));
    json.push_str(&format!("    \"total_curves\": {},\n", curve_aggs.len()));
    json.push_str(&format!("    \"targets_per_curve\": {},\n", targets_per_curve));
    json.push_str(&format!("    \"total_solves\": {},\n", total_solves));
    json.push_str(&format!("    \"total_verified\": {},\n", total_verified));
    json.push_str(&format!("    \"ic2_speedup_ops30_18_20b\": {:.4},\n", ic2_speedup_ops30_18_20));
    json.push_str(&format!("    \"ic2_speedup_finv_18_20b\": {:.4},\n", ic2_speedup_finv_18_20));
    json.push_str(&format!("    \"ic2_speedup_wall_18_20b\": {:.4},\n", ic2_speedup_wall_18_20));
    json.push_str(&format!("    \"rho_speedup_ops30_16_24b\": {:.4},\n", rho_speedup_ops30_16_24));
    json.push_str(&format!("    \"rho_speedup_wall_16_24b\": {:.4},\n", rho_speedup_wall_16_24));
    json.push_str(&format!("    \"gap_ic2_vs_rho_ops30_18b\": {:.4},\n", gap_ic2_vs_rho_ops30_18b));
    json.push_str(&format!("    \"gap_ic3_vs_rho_ops30_18b\": {:.4},\n", gap_ic3_vs_rho_ops30_18b));
    json.push_str(&format!("    \"gap_ic2_vs_rho_ops30_20b\": {:.4},\n", gap_ic2_vs_rho_ops30_20b));
    json.push_str(&format!("    \"gap_ic2_vs_rho_fmul_20b\": {:.4},\n", gap_ic2_vs_rho_fmul_20b));
    json.push_str(&format!("    \"gap_ic2_vs_rho_wall_20b\": {:.4},\n", gap_ic2_vs_rho_wall_20b));
    json.push_str(&format!("    \"gap_ic3_vs_rho_ops30_20b\": {:.4},\n", gap_ic3_vs_rho_ops30_20b));
    json.push_str(&format!("    \"gap_ic3_vs_rho_fmul_20b\": {:.4},\n", gap_ic3_vs_rho_fmul_20b));
    json.push_str(&format!("    \"gap_ic3_vs_rho_wall_20b\": {:.4},\n", gap_ic3_vs_rho_wall_20b));
    json.push_str(&format!("    \"rho_eng_min_ram_bytes\": {},\n", min_rho_eng_ram));
    json.push_str(&format!("    \"rho_eng_max_ram_bytes\": {},\n", max_rho_eng_ram));
    json.push_str("    \"ols_fmul\": {\n");
    json.push_str(&format!("      \"naive_ic_m2\": {},\n", format_ols(&ols_naive_ic2.0)));
    json.push_str(&format!("      \"engineered_ic_m2\": {},\n", format_ols(&ols_eng_ic2.0)));
    json.push_str(&format!("      \"engineered_ic_m3\": {},\n", format_ols(&ols_eng_ic3.0)));
    json.push_str(&format!("      \"naive_rho_affine\": {},\n", format_ols(&ols_naive_rho_all.0)));
    json.push_str(&format!("      \"engineered_rho_batch64_neg\": {}\n", format_ols(&ols_eng_rho_all.0)));
    json.push_str("    },\n");
    json.push_str("    \"ols_ops30\": {\n");
    json.push_str(&format!("      \"naive_ic_m2\": {},\n", format_ols(&ols_naive_ic2.1)));
    json.push_str(&format!("      \"engineered_ic_m2\": {},\n", format_ols(&ols_eng_ic2.1)));
    json.push_str(&format!("      \"engineered_ic_m3\": {},\n", format_ols(&ols_eng_ic3.1)));
    json.push_str(&format!("      \"naive_rho_affine\": {},\n", format_ols(&ols_naive_rho_all.1)));
    json.push_str(&format!("      \"engineered_rho_batch64_neg\": {}\n", format_ols(&ols_eng_rho_all.1)));
    json.push_str("    },\n");
    json.push_str("    \"ols_ops30_asymp_16plus\": {\n");
    json.push_str(&format!("      \"naive_ic_m2\": {},\n", format_ols(&ols_naive_ic2_a.1)));
    json.push_str(&format!("      \"engineered_ic_m2\": {},\n", format_ols(&ols_eng_ic2_a.1)));
    json.push_str(&format!("      \"engineered_ic_m3\": {},\n", format_ols(&ols_eng_ic3_a.1)));
    json.push_str(&format!("      \"naive_rho_affine\": {},\n", format_ols(&ols_naive_rho_a.1)));
    json.push_str(&format!("      \"engineered_rho_batch64_neg\": {}\n", format_ols(&ols_eng_rho_a.1)));
    json.push_str("    },\n");
    json.push_str("    \"ols_fmul_asymp_16plus\": {\n");
    json.push_str(&format!("      \"naive_ic_m2\": {},\n", format_ols(&ols_naive_ic2_a.0)));
    json.push_str(&format!("      \"engineered_ic_m2\": {},\n", format_ols(&ols_eng_ic2_a.0)));
    json.push_str(&format!("      \"engineered_ic_m3\": {},\n", format_ols(&ols_eng_ic3_a.0)));
    json.push_str(&format!("      \"naive_rho_affine\": {},\n", format_ols(&ols_naive_rho_a.0)));
    json.push_str(&format!("      \"engineered_rho_batch64_neg\": {}\n", format_ols(&ols_eng_rho_a.0)));
    json.push_str("    },\n");
    json.push_str("    \"ols_wall_us\": {\n");
    json.push_str(&format!("      \"naive_ic_m2\": {},\n", format_ols(&ols_naive_ic2.2)));
    json.push_str(&format!("      \"engineered_ic_m2\": {},\n", format_ols(&ols_eng_ic2.2)));
    json.push_str(&format!("      \"engineered_ic_m3\": {},\n", format_ols(&ols_eng_ic3.2)));
    json.push_str(&format!("      \"naive_rho_affine\": {},\n", format_ols(&ols_naive_rho_all.2)));
    json.push_str(&format!("      \"engineered_rho_batch64_neg\": {}\n", format_ols(&ols_eng_rho_all.2)));
    json.push_str("    }\n  },\n");

    // Panel 2 rows
    json.push_str("  \"panel2_curves\": [\n");
    for (idx, c) in curve_aggs.iter().enumerate() {
        let comma = if idx + 1 < curve_aggs.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"log2_n\": {:.6}, \"is_shootout\": {}, \"solvers\": {{\n",
            c.bits, c.p, c.a, c.b, c.order, c.log2_n, c.is_shootout
        ));
        for (s_idx, (sname, st)) in c.reports.iter().enumerate() {
            let scomma = if s_idx + 1 < c.reports.len() { "," } else { "" };
            json.push_str(&format!(
                "      \"{}\": {{\"solves\": {}, \"verified\": {}, \"mean_fmul\": {:.2}, \"mean_finv\": {:.2}, \"mean_ops30\": {:.2}, \"mean_wall_us\": {:.3}, \"max_peak_ram\": {}, \"mean_steps_or_trials\": {:.2}, \"mean_fb_size\": {:.2}, \"mean_full_rels\": {:.2}, \"mean_lp1_merges\": {:.2}, \"mean_core_rows\": {:.2}, \"mean_core_cols\": {:.2}, \"mean_la_fmul\": {:.2}}}{}\n",
                sname, st.solves, st.verified, st.mean_fmul, st.mean_finv, st.mean_ops30,
                st.mean_wall_us, st.max_peak_ram, st.mean_steps_or_trials, st.mean_fb_size,
                st.mean_full_rels, st.mean_lp1_merges, st.mean_core_rows, st.mean_core_cols,
                st.mean_la_fmul, scomma
            ));
        }
        json.push_str(&format!("    }}}}{}\n", comma));
    }
    json.push_str("  ],\n");

    // Panel 3
    json.push_str("  \"panel3_crossover\": {\n");
    json.push_str(&format!("    \"c_rho_ops30\": {:.6},\n", c_rho_ops30));
    json.push_str(&format!("    \"c_rho_fmul\": {:.6},\n", c_rho_fmul));
    json.push_str(&format!("    \"c_ic2_ops30\": {:.6},\n", c_ic2_ops30));
    json.push_str(&format!("    \"c_ic3_ops30\": {:.6},\n", c_ic3_ops30));
    json.push_str("    \"rows\": [\n");
    for (idx, r) in crossover_rows.iter().enumerate() {
        let comma = if idx + 1 < crossover_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"model\": \"{}\", \"alpha\": {:.6}, \"c_ic\": {:.6}, \"c_rho\": {:.6}, \"extra_speedup_k\": {:.1}, \"crossover_bits_n0\": {:.4}, \"log2_gap_32b\": {:.4}, \"log2_gap_64b\": {:.4}, \"log2_gap_128b\": {:.4}, \"log2_gap_256b\": {:.4}}}{}\n",
            r.model_name, r.alpha, r.c_ic, r.c_rho, r.extra_speedup_k, r.crossover_bits_n0,
            r.log2_gap_at_32b, r.log2_gap_at_64b, r.log2_gap_at_128b, r.log2_gap_at_256b, comma
        ));
    }
    json.push_str("    ]\n  }\n}\n");

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create out dir");
        }
    }
    fs::write(&out_path, &json).expect("write results.json");

    let b64 = panel1.batch_rows.last().expect("B=64 row");
    println!(
        "Wave 68A complete in {:.3}s: P1 field {}/{}, curve {}/{}, B=64 speedup {:.2}x; P2 {}/{} verified, IC2 speedup {:.2}x ops30 / {:.2}x wall (18..20b), Rho speedup {:.2}x ops30 / {:.2}x wall (16..24b); OLS ops30: IC2={:.4}, IC3={:.4}, RhoEng={:.4}; 20b gap IC2/Rho={:.2}x, IC3/Rho={:.2}x",
        total_wall_s,
        panel1.field_ops_matched,
        panel1.field_ops_tested,
        panel1.curve_ops_matched,
        panel1.curve_ops_tested,
        b64.wall_speedup_vs_naive,
        total_verified,
        total_solves,
        ic2_speedup_ops30_18_20,
        ic2_speedup_wall_18_20,
        rho_speedup_ops30_16_24,
        rho_speedup_wall_16_24,
        ols_eng_ic2.1.slope,
        ols_eng_ic3.1.slope,
        ols_eng_rho_all.1.slope,
        gap_ic2_vs_rho_ops30_20b,
        gap_ic3_vs_rho_ops30_20b,
    );
}
