#![forbid(unsafe_code)]

use prime_schoof_sea_vs_ecdlp::*;
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Minimal zero-dep SEEDS.json parser for our fixed schema
// ---------------------------------------------------------------------------

struct SeedConfig {
    study_id: String,
    streams: HashMap<String, u64>,
    panel1_curve_bits: Vec<u32>,
    panel4_crossover_extra_bits: Vec<u32>,
    schoof_primes: Vec<u64>,
    elkies_audit_primes: Vec<u64>,
    disjointness_primes: Vec<u64>,
    panel2_composite_bits: Vec<u32>,
    smoothness_bound: u64,
    mi_targets_per_curve: usize,
    panel3_cold_curve_bits: Vec<u32>,
    min_elkies_primes_in_3_5_7: usize,
    velu_checks_per_pair: usize,
    leakage_targets_per_curve: usize,
    leakage_primes: Vec<u64>,
    mi_value_bins: usize,
    rho_seeds_per_curve: usize,
}

fn extract_str_field(src: &str, key: &str) -> String {
    let pat = format!("\"{key}\"");
    let pos = src.find(&pat).unwrap_or_else(|| panic!("missing {key}"));
    let after = &src[pos + pat.len()..];
    let colon = after.find(':').unwrap();
    let rest = after[colon + 1..].trim_start();
    assert!(rest.starts_with('"'));
    let end = rest[1..].find('"').unwrap();
    rest[1..1 + end].to_string()
}

fn extract_u64_field(src: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = src.find(&pat).unwrap_or_else(|| panic!("missing {key}"));
    let after = &src[pos + pat.len()..];
    let colon = after.find(':').unwrap();
    let rest = after[colon + 1..].trim_start();
    let num: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
    num.parse::<u64>().unwrap()
}

fn extract_u64_array(src: &str, key: &str) -> Vec<u64> {
    let pat = format!("\"{key}\"");
    let pos = src.find(&pat).unwrap_or_else(|| panic!("missing {key}"));
    let after = &src[pos + pat.len()..];
    let lb = after.find('[').unwrap();
    let rb = after[lb..].find(']').unwrap();
    let inner = &after[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u64>().unwrap())
            }
        })
        .collect()
}

fn parse_seeds(path: &PathBuf) -> SeedConfig {
    let raw = fs::read_to_string(path).expect("failed to read SEEDS.json");
    let stream_names = [
        "panel1_curve_gen",
        "panel1_cz_split",
        "panel2_composite_gen",
        "panel2_composite_targets",
        "panel2_composite_rho",
        "panel3_cold_curve_gen",
        "panel3_velu_checks",
        "panel3_leakage_targets",
        "panel4_crossover_gen",
        "panel4_ecdlp_targets",
        "panel4_rho_walks",
    ];
    let mut streams = HashMap::new();
    for name in stream_names {
        streams.insert(name.to_string(), extract_u64_field(&raw, name));
    }
    SeedConfig {
        study_id: extract_str_field(&raw, "study_id"),
        streams,
        panel1_curve_bits: extract_u64_array(&raw, "panel1_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel4_crossover_extra_bits: extract_u64_array(&raw, "panel4_crossover_extra_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        schoof_primes: extract_u64_array(&raw, "schoof_primes"),
        elkies_audit_primes: extract_u64_array(&raw, "elkies_audit_primes"),
        disjointness_primes: extract_u64_array(&raw, "disjointness_primes"),
        panel2_composite_bits: extract_u64_array(&raw, "panel2_composite_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        smoothness_bound: extract_u64_field(&raw, "smoothness_bound"),
        mi_targets_per_curve: extract_u64_field(&raw, "mi_targets_per_curve") as usize,
        panel3_cold_curve_bits: extract_u64_array(&raw, "panel3_cold_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        min_elkies_primes_in_3_5_7: extract_u64_field(&raw, "min_elkies_primes_in_3_5_7") as usize,
        velu_checks_per_pair: extract_u64_field(&raw, "velu_checks_per_pair") as usize,
        leakage_targets_per_curve: extract_u64_field(&raw, "leakage_targets_per_curve") as usize,
        leakage_primes: extract_u64_array(&raw, "leakage_primes"),
        mi_value_bins: extract_u64_field(&raw, "mi_value_bins") as usize,
        rho_seeds_per_curve: extract_u64_field(&raw, "rho_seeds_per_curve") as usize,
    }
}

fn fmt_ols_json(fit: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}}",
        fit.n, fit.slope, fit.intercept, fit.r2, fit.se_slope, fit.ci95_lo, fit.ci95_hi
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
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
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("--seeds required");
    let out_path = out_path.expect("--out required");
    let cfg = parse_seeds(&seeds_path);
    let t_total = Instant::now();

    // =========================================================================
    // PANEL 1 & PANEL 4A: Schoof Point Counting + Elkies/Atkin CZ + Crossover
    // =========================================================================
    let mut rng_p1 = SplitMix64::new(cfg.streams["panel1_curve_gen"]);
    let mut rng_cz = SplitMix64::new(cfg.streams["panel1_cz_split"]);
    let mut rng_xover = SplitMix64::new(cfg.streams["panel4_crossover_gen"]);

    let mut pc_curves: Vec<(bool, CurveInstance)> = Vec::new();
    for &b in &cfg.panel1_curve_bits {
        pc_curves.push((true, generate_prime_order_curve(b, 0, &mut rng_p1)));
    }
    for &b in &cfg.panel4_crossover_extra_bits {
        pc_curves.push((false, generate_prime_order_curve(b, 0, &mut rng_xover)));
    }

    let mut p1_rows_json = Vec::new();
    let mut p1_12_22_exact = 0usize;
    let mut p1_all_exact = 0usize;
    let mut elkies_pairs_12_22 = 0usize;
    let mut atkin_pairs_12_22 = 0usize;
    let mut ramified_pairs_12_22 = 0usize;
    let mut elkies_vieta_ok = 0usize;
    let mut elkies_cz_ok = 0usize;
    let mut elkies_sea_trace_ok = 0usize;
    let mut sea_elkies_speedups: Vec<f64> = Vec::new();
    let mut atkin_cz_ok = 0usize;

    let mut xs_log2_p_all = Vec::new();
    let mut ys_schoof_ops30_all = Vec::new();
    let mut ys_schoof_fmul_all = Vec::new();
    let mut ys_scan_ops30_all = Vec::new();
    let mut ys_fbsgs_ops30_all = Vec::new();
    let mut ys_hbsgs_ops30_all = Vec::new();

    let mut xs_log2_p_12_22 = Vec::new();
    let mut ys_schoof_ops30_12_22 = Vec::new();

    let mut xover_bits_vs_scan_ops30: Option<u32> = None;
    let mut xover_bits_vs_fbsgs_ops30: Option<u32> = None;
    let mut xover_bits_vs_scan_wall: Option<u32> = None;
    let mut max_speedup_scan_ops30 = 0.0f64;
    let mut max_speedup_fbsgs_ops30 = 0.0f64;

    for (idx, (in_core_12_22, inst)) in pc_curves.iter().enumerate() {
        // 1. Schoof exact point counting
        let t0 = Instant::now();
        let mut ops_schoof = OpsCounter::default();
        let sch = schoof_count_points(&inst.curve, &cfg.schoof_primes, &mut ops_schoof);
        let schoof_ms = t0.elapsed().as_secs_f64() * 1000.0;
        let exact_ok = sch.order == inst.order && sch.trace == inst.trace;
        assert!(exact_ok, "Schoof mismatch at curve {idx}");
        p1_all_exact += 1;
        if *in_core_12_22 {
            p1_12_22_exact += 1;
        }

        // 2. O(p^{1/2}) Hasse-interval scan
        let t1 = Instant::now();
        let mut ops_scan = OpsCounter::default();
        let ord_scan = count_points_hasse_scan(&inst.curve, 1000 + idx as u64, &mut ops_scan);
        let scan_ms = t1.elapsed().as_secs_f64() * 1000.0;
        assert_eq!(ord_scan, inst.order);

        // 3. O(p^{1/2}) full-range BSGS over [1, 2p]
        let t2 = Instant::now();
        let mut ops_fbsgs = OpsCounter::default();
        let ord_fbsgs = count_points_full_bsgs(&inst.curve, 2000 + idx as u64, &mut ops_fbsgs);
        let fbsgs_ms = t2.elapsed().as_secs_f64() * 1000.0;
        assert_eq!(ord_fbsgs, inst.order);

        // 4. O(p^{1/4}) Shanks-Mestre Hasse-interval BSGS
        let t3 = Instant::now();
        let mut ops_hbsgs = OpsCounter::default();
        let ord_hbsgs = count_points_hasse_bsgs(&inst.curve, 3000 + idx as u64, &mut ops_hbsgs);
        let hbsgs_ms = t3.elapsed().as_secs_f64() * 1000.0;
        assert_eq!(ord_hbsgs, inst.order);

        // Elkies vs Atkin + Cantor-Zassenhaus on core 28 curves (12..22b) for ell in {3, 5, 7}
        let mut curve_elk_cnt = 0usize;
        let mut curve_atk_cnt = 0usize;
        if *in_core_12_22 {
            let mut cz_ops = OpsCounter::default();
            let psi = div_poly_table(&inst.curve, 16, &mut cz_ops);
            for &ell in &cfg.elkies_audit_primes {
                let aud = audit_elkies_atkin(
                    &inst.curve,
                    inst.trace,
                    ell,
                    &psi,
                    &mut rng_cz,
                    &mut cz_ops,
                );
                assert!(aud.vieta_ok && aud.cz_verified, "Elkies/CZ check failed");
                match aud.class {
                    PrimeClass::Elkies => {
                        elkies_pairs_12_22 += 1;
                        elkies_vieta_ok += 1;
                        elkies_cz_ok += 1;
                        curve_elk_cnt += 1;
                        // Benchmark SEA degree-(ell-1)/2 eigenvalue trace recovery vs full psi_ell Schoof step
                        let hk = aud.kernel_h1.as_ref().unwrap();
                        let mut sea_ops = OpsCounter::default();
                        let (_, sea_t) =
                            sea_t_mod_ell_from_kernel(&inst.curve, ell, hk, &psi, &mut sea_ops);
                        let mut sch_ell_ops = OpsCounter::default();
                        let sch_t = schoof_t_mod_ell(&inst.curve, ell, &psi, &mut sch_ell_ops);
                        assert_eq!(sea_t, sch_t);
                        assert_eq!(sea_t, inst.trace.rem_euclid(ell as i64) as u64);
                        elkies_sea_trace_ok += 1;
                        sea_elkies_speedups
                            .push(sch_ell_ops.ops30() as f64 / sea_ops.ops30().max(1) as f64);
                    }
                    PrimeClass::Atkin => {
                        atkin_pairs_12_22 += 1;
                        atkin_cz_ok += 1;
                        curve_atk_cnt += 1;
                    }
                    PrimeClass::Ramified => {
                        ramified_pairs_12_22 += 1;
                    }
                }
            }
        }

        let log2_p = (inst.curve.p as f64).log2();
        xs_log2_p_all.push(log2_p);
        ys_schoof_ops30_all.push((ops_schoof.ops30() as f64).log2());
        ys_schoof_fmul_all.push((ops_schoof.fmul as f64).log2());
        ys_scan_ops30_all.push((ops_scan.ops30() as f64).log2());
        ys_fbsgs_ops30_all.push((ops_fbsgs.ops30() as f64).log2());
        ys_hbsgs_ops30_all.push((ops_hbsgs.ops30() as f64).log2());

        if *in_core_12_22 {
            xs_log2_p_12_22.push(log2_p);
            ys_schoof_ops30_12_22.push((ops_schoof.ops30() as f64).log2());
        }

        let speedup_scan = ops_scan.ops30() as f64 / ops_schoof.ops30() as f64;
        let speedup_fbsgs = ops_fbsgs.ops30() as f64 / ops_schoof.ops30() as f64;
        if speedup_scan > max_speedup_scan_ops30 {
            max_speedup_scan_ops30 = speedup_scan;
        }
        if speedup_fbsgs > max_speedup_fbsgs_ops30 {
            max_speedup_fbsgs_ops30 = speedup_fbsgs;
        }
        if ops_schoof.ops30() < ops_scan.ops30() && xover_bits_vs_scan_ops30.is_none() {
            xover_bits_vs_scan_ops30 = Some(inst.bits);
        }
        if ops_schoof.ops30() < ops_fbsgs.ops30() && xover_bits_vs_fbsgs_ops30.is_none() {
            xover_bits_vs_fbsgs_ops30 = Some(inst.bits);
        }
        if schoof_ms < scan_ms && xover_bits_vs_scan_wall.is_none() {
            xover_bits_vs_scan_wall = Some(inst.bits);
        }

        p1_rows_json.push(format!(
            "{{\"idx\":{},\"in_core_12_22\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"trace\":{},\"schoof_order\":{},\"max_ell\":{},\"schoof_ops30\":{},\"schoof_fmul\":{},\"schoof_ms\":{:.4},\"hasse_scan_ops30\":{},\"hasse_scan_ms\":{:.4},\"full_bsgs_ops30\":{},\"full_bsgs_ms\":{:.4},\"hasse_bsgs_ops30\":{},\"hasse_bsgs_ms\":{:.4},\"elkies_357\":{},\"atkin_357\":{}}}",
            idx,
            in_core_12_22,
            inst.bits,
            inst.curve.p,
            inst.curve.a,
            inst.curve.b,
            inst.order,
            inst.trace,
            sch.order,
            *sch.primes_used.last().unwrap(),
            ops_schoof.ops30(),
            ops_schoof.fmul,
            schoof_ms,
            ops_scan.ops30(),
            scan_ms,
            ops_fbsgs.ops30(),
            fbsgs_ms,
            ops_hbsgs.ops30(),
            hbsgs_ms,
            curve_elk_cnt,
            curve_atk_cnt
        ));
    }

    let ols_schoof_12_22 = ols_fit(&xs_log2_p_12_22, &ys_schoof_ops30_12_22);
    let ols_schoof_12_30 = ols_fit(&xs_log2_p_all, &ys_schoof_ops30_all);
    let ols_schoof_fmul_12_30 = ols_fit(&xs_log2_p_all, &ys_schoof_fmul_all);
    let ols_scan_12_30 = ols_fit(&xs_log2_p_all, &ys_scan_ops30_all);
    let ols_fbsgs_12_30 = ols_fit(&xs_log2_p_all, &ys_fbsgs_ops30_all);
    let ols_hbsgs_12_30 = ols_fit(&xs_log2_p_all, &ys_hbsgs_ops30_all);
    let mean_sea_elkies_speedup = if sea_elkies_speedups.is_empty() {
        1.0
    } else {
        sea_elkies_speedups.iter().sum::<f64>() / sea_elkies_speedups.len() as f64
    };
    let est_xover_hasse_scan_bits = (ols_schoof_12_30.intercept - ols_scan_12_30.intercept)
        / (ols_scan_12_30.slope - ols_schoof_12_30.slope);
    let est_xover_full_bsgs_bits = (ols_schoof_12_30.intercept - ols_fbsgs_12_30.intercept)
        / (ols_fbsgs_12_30.slope - ols_schoof_12_30.slope);

    eprintln!(
        "[Panel 1/4A] Schoof {}/28 (12..22b), {}/36 (12..30b) exact | slope(12..30b)={:.4} vs HasseScan={:.4}, FullBSGS={:.4}, HasseBSGS={:.4} | Elkies={} Atkin={} (100% CZ)",
        p1_12_22_exact,
        p1_all_exact,
        ols_schoof_12_30.slope,
        ols_scan_12_30.slope,
        ols_fbsgs_12_30.slope,
        ols_hbsgs_12_30.slope,
        elkies_pairs_12_22,
        atkin_pairs_12_22
    );

    // =========================================================================
    // PANEL 2: Composite-Order ell | #E(F_p) Pohlig-Hellman Positive Control
    // =========================================================================
    let mut rng_p2 = SplitMix64::new(cfg.streams["panel2_composite_gen"]);
    let mut rng_p2_t = SplitMix64::new(cfg.streams["panel2_composite_targets"]);
    let mut rng_p2_rho = SplitMix64::new(cfg.streams["panel2_composite_rho"]);

    let mut p2_rows_json = Vec::new();
    let mut p2_ph_verified = 0usize;
    let mut p2_rho_verified = 0usize;
    let mut p2_cof_pairs = 0usize;
    let mut p2_cof_exact = 0usize;
    let mut p2_cof_total = 0usize;
    let mut p2_mi_norms = Vec::new();
    let mut p2_bin_mi_bits = Vec::new();
    let mut p2_bin_aucs = Vec::new();

    let mut xs_p2_log2_n = Vec::new();
    let mut ys_p2_ph_ops30 = Vec::new();
    let mut ys_p2_rho_ops30 = Vec::new();
    let mut speedups_16_20 = Vec::new();
    let mut speedups_20 = Vec::new();

    for (idx, &bits) in cfg.panel2_composite_bits.iter().enumerate() {
        let comp = generate_composite_smooth_curve(bits, cfg.smoothness_bound, &mut rng_p2);
        let k_secret = rng_p2_t.range(2, comp.order - 1);
        let mut setup_ops = OpsCounter::default();
        let q_pt = comp.curve.scalar_mul(k_secret, comp.gen, &mut setup_ops);

        // Live Pohlig-Hellman solve
        let t0 = Instant::now();
        let mut ops_ph = OpsCounter::default();
        let k_ph = pohlig_hellman_solve(&comp.curve, comp.gen, q_pt, comp.order, &mut ops_ph);
        let ph_ms = t0.elapsed().as_secs_f64() * 1000.0;
        let ph_ok = k_ph == k_secret
            && comp.curve.scalar_mul(k_ph, comp.gen, &mut setup_ops) == q_pt;
        assert!(ph_ok, "Pohlig-Hellman failed on composite curve {idx}");
        p2_ph_verified += 1;

        // Matched W=16 <-1>-Pollard rho solve
        let t1 = Instant::now();
        let rho_res = pollard_rho_w16_neg(
            &comp.curve,
            comp.gen,
            q_pt,
            comp.order,
            rng_p2_rho.next_u64(),
            None,
        );
        let rho_ms = t1.elapsed().as_secs_f64() * 1000.0;
        assert!(
            rho_res.verified && rho_res.k == k_secret,
            "Composite rho failed on curve {idx}"
        );
        p2_rho_verified += 1;

        // Cofactor projection MI audit across dividing primes in {3, 5, 7, 11, 13}
        let mut div_primes = Vec::new();
        for &ell in &[3u64, 5, 7, 11, 13] {
            if comp.order.is_multiple_of(ell) {
                div_primes.push(ell);
            }
        }
        // Precompute random targets for this curve
        let mut ks = Vec::with_capacity(cfg.mi_targets_per_curve);
        let mut qs = Vec::with_capacity(cfg.mi_targets_per_curve);
        for _ in 0..cfg.mi_targets_per_curve {
            let k = rng_p2_t.range(1, comp.order);
            ks.push(k);
            qs.push(comp.curve.scalar_mul(k, comp.gen, &mut setup_ops));
        }
        for &ell in &div_primes {
            p2_cof_pairs += 1;
            let cof = comp.order / ell;
            let g_sub = comp.curve.scalar_mul(cof, comp.gen, &mut setup_ops);
            let mut sub_tbl = Vec::with_capacity(ell as usize);
            let mut acc = Point::Infinity;
            for r in 0..ell {
                sub_tbl.push(acc);
                if r + 1 < ell {
                    acc = comp.curve.add(acc, g_sub, &mut setup_ops);
                }
            }
            let mut obs_x = Vec::with_capacity(ks.len());
            let mut lab_y = Vec::with_capacity(ks.len());
            let mut bin_scores = Vec::with_capacity(ks.len());
            let mut bin_labels = Vec::with_capacity(ks.len());
            let mut bin_x = Vec::with_capacity(ks.len());
            let mut bin_y = Vec::with_capacity(ks.len());
            for (&k, &qp) in ks.iter().zip(qs.iter()) {
                let q_sub = comp.curve.scalar_mul(cof, qp, &mut setup_ops);
                let rec = sub_tbl.iter().position(|&tp| tp == q_sub).unwrap() as u64;
                p2_cof_total += 1;
                if rec == k % ell {
                    p2_cof_exact += 1;
                }
                obs_x.push(rec as usize);
                lab_y.push((k % ell) as usize);
                let is_hi = (k % ell) < (ell / 2);
                let pred_hi = rec < (ell / 2);
                bin_scores.push(if pred_hi { 1.0 } else { 0.0 });
                bin_labels.push(is_hi);
                bin_x.push(usize::from(pred_hi));
                bin_y.push(usize::from(is_hi));
            }
            let (_, _, mi_norm) = mutual_info_discrete(&obs_x, &lab_y, ell as usize, ell as usize);
            p2_mi_norms.push(mi_norm);
            let (_, _, bin_mi_norm) = mutual_info_discrete(&bin_x, &bin_y, 2, 2);
            p2_bin_mi_bits.push(bin_mi_norm);
            p2_bin_aucs.push(roc_auc(&bin_scores, &bin_labels));
        }
        // Also check 2-torsion exact 1.0000 bit if 2 | order
        if comp.order.is_multiple_of(2) {
            let cof2 = comp.order / 2;
            let mut bx = Vec::with_capacity(ks.len());
            let mut by = Vec::with_capacity(ks.len());
            for (&k, &qp) in ks.iter().zip(qs.iter()) {
                let q2 = comp.curve.scalar_mul(cof2, qp, &mut setup_ops);
                let bit = usize::from(q2 != Point::Infinity);
                assert_eq!(bit, (k % 2) as usize);
                bx.push(bit);
                by.push((k % 2) as usize);
            }
            let (mi_bits, _, _) = mutual_info_discrete(&bx, &by, 2, 2);
            p2_bin_mi_bits.push(mi_bits);
        }

        let speedup = rho_res.ops.ops30() as f64 / ops_ph.ops30() as f64;
        if bits >= 16 {
            speedups_16_20.push(speedup);
        }
        if bits == 20 {
            speedups_20.push(speedup);
        }
        xs_p2_log2_n.push((comp.order as f64).log2());
        ys_p2_ph_ops30.push((ops_ph.ops30() as f64).log2());
        ys_p2_rho_ops30.push((rho_res.ops.ops30() as f64).log2());

        p2_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"ph_ops30\":{},\"ph_ms\":{:.4},\"rho_ops30\":{},\"rho_steps\":{},\"rho_ms\":{:.4},\"speedup_ops30\":{:.3}}}",
            idx,
            bits,
            comp.curve.p,
            comp.order,
            ops_ph.ops30(),
            ph_ms,
            rho_res.ops.ops30(),
            rho_res.steps,
            rho_ms,
            speedup
        ));
    }

    let ols_p2_ph = ols_fit(&xs_p2_log2_n, &ys_p2_ph_ops30);
    let ols_p2_rho = ols_fit(&xs_p2_log2_n, &ys_p2_rho_ops30);
    let mean_mi_norm = p2_mi_norms.iter().sum::<f64>() / p2_mi_norms.len() as f64;
    let min_mi_norm = p2_mi_norms.iter().copied().fold(f64::INFINITY, f64::min);
    let mean_bin_auc = p2_bin_aucs.iter().sum::<f64>() / p2_bin_aucs.len() as f64;
    let sp16_min = speedups_16_20.iter().copied().fold(f64::INFINITY, f64::min);
    let sp16_max = speedups_16_20.iter().copied().fold(0.0f64, f64::max);
    let sp20_mean = speedups_20.iter().sum::<f64>() / speedups_20.len() as f64;

    eprintln!(
        "[Panel 2] Composite PH {}/24 verified | PH slope={:.4} vs Rho slope={:.4} | 16..20b speedup {:.1}x..{:.1}x (20b mean {:.1}x) | cofactor exact {}/{} MI_norm={:.6}",
        p2_ph_verified,
        ols_p2_ph.slope,
        ols_p2_rho.slope,
        sp16_min,
        sp16_max,
        sp20_mean,
        p2_cof_exact,
        p2_cof_total,
        mean_mi_norm
    );

    // =========================================================================
    // PANEL 3: Core Cold Prime-Order E(F_p) Audit (28 Curves 12..18b)
    // =========================================================================
    let mut rng_p3_gen = SplitMix64::new(cfg.streams["panel3_cold_curve_gen"]);
    let mut rng_p3_velu = SplitMix64::new(cfg.streams["panel3_velu_checks"]);
    let mut rng_p3_leak = SplitMix64::new(cfg.streams["panel3_leakage_targets"]);

    let mut cold_curves: Vec<CurveInstance> = Vec::with_capacity(cfg.panel3_cold_curve_bits.len());
    for &bits in &cfg.panel3_cold_curve_bits {
        // Every prime-order curve with N > 3 has ell=3 non-Elkies (since ell=3 Elkies forces
        // eigenvalues {1,2} mod 3 => 3 | #E), so min_elkies_primes_in_3_5_7 = 2 selects curves
        // where BOTH ell=5 and ell=7 are Elkies (56 (curve,ell) pairs = 112 distinct eigenspace
        // isogenies in {5,7}, plus Elkies ell=11 pairs for >= 60 distinct (curve,ell) pairs).
        let inst = generate_prime_order_curve(
            bits,
            cfg.min_elkies_primes_in_3_5_7,
            &mut rng_p3_gen,
        );
        cold_curves.push(inst);
    }

    // 3A: E(F_p)[ell] = {O} Disjointness across 28 * 6 = 168 (curve, ell) pairs
    let mut disj_pairs = 0usize;
    let mut disj_zero_root_pairs = 0usize;
    let mut disj_total_roots_on_e = 0usize;
    let mut disj_fp_roots_on_twist = 0usize;

    // 3B: Explicit Velu Elkies ell-isogeny pushforward across all Elkies (curve, ell) pairs
    // (both eigenspaces h1, h2 for ell in {3, 5, 7} -> 56 pairs / 112 distinct isogenies, plus ell=11 -> >= 60 pairs)
    let mut velu_pairs = 0usize;
    let mut velu_isogenies_357 = 0usize;
    let mut velu_total_point_checks = 0usize;
    let mut velu_on_curve_ok = 0usize;
    let mut velu_order_inv_ok = 0usize;
    let mut velu_dlp_preserved_ok = 0usize;
    let mut velu_schoof_order_ok = 0usize;
    let mut curve_first_elkies: Vec<(u64, VeluIsogeny)> = Vec::new();
    let mut curve_elkies_kernels: Vec<HashMap<u64, Poly>> = Vec::new();
    let mut curve_psi_tables: Vec<Vec<Poly>> = Vec::new();

    for inst in &cold_curves {
        let mut ops = OpsCounter::default();
        let psi = div_poly_table(&inst.curve, 24, &mut ops);

        // 3A check
        let f_poly = Poly::from_coeffs(vec![inst.curve.b, inst.curve.a, 0, 1], inst.curve.p);
        for &ell in &cfg.disjointness_primes {
            disj_pairs += 1;
            let poly_check = if ell == 2 {
                &f_poly
            } else {
                &psi[ell as usize]
            };
            let fp_roots = poly_fp_roots(poly_check, inst.curve.p, &mut rng_p3_velu, &mut ops);
            let mut roots_on_e = 0usize;
            for r in fp_roots {
                let rhs = inst.curve.rhs_raw(r);
                if rhs == 0 || legendre_raw(rhs, inst.curve.p) == 1 {
                    roots_on_e += 1;
                } else {
                    disj_fp_roots_on_twist += 1;
                }
            }
            disj_total_roots_on_e += roots_on_e;
            if roots_on_e == 0 {
                disj_zero_root_pairs += 1;
            }
        }

        // 3B check
        let mut kernels_map: HashMap<u64, Poly> = HashMap::new();
        let mut first_iso: Option<(u64, VeluIsogeny)> = None;
        for &ell in &cfg.elkies_audit_primes {
            let aud = audit_elkies_atkin(
                &inst.curve,
                inst.trace,
                ell,
                &psi,
                &mut rng_p3_velu,
                &mut ops,
            );
            assert!(aud.cz_verified && aud.vieta_ok);
            if aud.class == PrimeClass::Elkies {
                velu_pairs += 1;
                let h1 = aud.kernel_h1.unwrap();
                let h2 = aud.kernel_h2.unwrap();
                for (ei, hk) in [&h1, &h2].iter().enumerate() {
                    velu_isogenies_357 += 1;
                    let iso = VeluIsogeny::from_kernel(&inst.curve, hk, &mut ops);
                    assert!(iso.dst.is_nonsingular());
                    let g_dst = iso.eval_point(inst.gen, &mut ops);
                    assert!(iso.dst.is_on_curve(g_dst) && g_dst != Point::Infinity);
                    let ord_inv = iso.dst.scalar_mul(inst.order, g_dst, &mut ops) == Point::Infinity;
                    assert!(ord_inv);
                    velu_order_inv_ok += 1;
                    let sch_dst = schoof_count_points(&iso.dst, &cfg.schoof_primes, &mut ops);
                    assert_eq!(sch_dst.order, inst.order);
                    velu_schoof_order_ok += 1;

                    for _ in 0..cfg.velu_checks_per_pair {
                        let k = rng_p3_velu.range(1, inst.order);
                        let q = inst.curve.scalar_mul(k, inst.gen, &mut ops);
                        let q_dst = iso.eval_point(q, &mut ops);
                        let q_dst_expected = iso.dst.scalar_mul(k, g_dst, &mut ops);
                        velu_total_point_checks += 1;
                        if iso.dst.is_on_curve(q_dst) {
                            velu_on_curve_ok += 1;
                        }
                        if q_dst == q_dst_expected {
                            velu_dlp_preserved_ok += 1;
                        }
                    }
                    if ei == 0 {
                        kernels_map.insert(ell, (*hk).clone());
                        if first_iso.is_none() {
                            first_iso = Some((ell, iso));
                        }
                    }
                }
            }
        }
        // Also check Elkies ell=11 when Elkies on this curve (adds distinct (curve, ell) pairs >= 60)
        if let Some((_, hk11)) = extract_first_elkies_kernel(&inst.curve, inst.trace, 11, &mut ops) {
            velu_pairs += 1;
            let iso = VeluIsogeny::from_kernel(&inst.curve, &hk11, &mut ops);
            assert!(iso.dst.is_nonsingular());
            let g_dst = iso.eval_point(inst.gen, &mut ops);
            assert!(iso.dst.is_on_curve(g_dst) && g_dst != Point::Infinity);
            assert_eq!(iso.dst.scalar_mul(inst.order, g_dst, &mut ops), Point::Infinity);
            velu_order_inv_ok += 1;
            let sch_dst = schoof_count_points(&iso.dst, &cfg.schoof_primes, &mut ops);
            assert_eq!(sch_dst.order, inst.order);
            velu_schoof_order_ok += 1;
            for _ in 0..cfg.velu_checks_per_pair {
                let k = rng_p3_velu.range(1, inst.order);
                let q = inst.curve.scalar_mul(k, inst.gen, &mut ops);
                let q_dst = iso.eval_point(q, &mut ops);
                let q_dst_expected = iso.dst.scalar_mul(k, g_dst, &mut ops);
                velu_total_point_checks += 1;
                if iso.dst.is_on_curve(q_dst) {
                    velu_on_curve_ok += 1;
                }
                if q_dst == q_dst_expected {
                    velu_dlp_preserved_ok += 1;
                }
            }
        }
        curve_first_elkies.push(first_iso.expect("each cold curve has >= 2 Elkies primes"));
        curve_elkies_kernels.push(kernels_map);
        curve_psi_tables.push(psi);
    }

    assert_eq!(disj_pairs, 168);
    assert_eq!(disj_zero_root_pairs, 168);
    assert_eq!(disj_total_roots_on_e, 0);
    assert!(velu_pairs >= 60, "need >= 60 Elkies pairs, got {velu_pairs}");
    assert_eq!(velu_on_curve_ok, velu_total_point_checks);
    assert_eq!(velu_dlp_preserved_ok, velu_total_point_checks);

    // 3C: Zero-Leakage Statistical Audit across 28,000 cold targets (1,000/curve)
    // Observables: psi_ell_val, psi_ell_leg (ell in {2,3,5,7}); h_ell_val, h_ell_leg (ell in {3,5,7} on Elkies curves)
    struct ObsAccum {
        scores: Vec<f64>,
        bin_labels: Vec<bool>,
        x_bins: Vec<usize>,
        y_mod: Vec<usize>,
        kx: usize,
        ky: usize,
    }
    impl ObsAccum {
        fn new(kx: usize, ky: usize) -> Self {
            Self {
                scores: Vec::new(),
                bin_labels: Vec::new(),
                x_bins: Vec::new(),
                y_mod: Vec::new(),
                kx,
                ky,
            }
        }
    }

    let kb = cfg.mi_value_bins;
    let mut accum: HashMap<(String, u64), ObsAccum> = HashMap::new();
    for &ell in &cfg.leakage_primes {
        accum.insert(("psi_val".to_string(), ell), ObsAccum::new(kb, ell as usize));
        accum.insert(("psi_leg".to_string(), ell), ObsAccum::new(2, ell as usize));
        if ell >= 5 {
            accum.insert(("h_val".to_string(), ell), ObsAccum::new(kb, ell as usize));
            accum.insert(("h_leg".to_string(), ell), ObsAccum::new(2, ell as usize));
        }
    }

    let mut total_cold_targets = 0usize;
    for (ci, inst) in cold_curves.iter().enumerate() {
        let p = inst.curve.p;
        let psi = &curve_psi_tables[ci];
        let kmap = &curve_elkies_kernels[ci];
        let mut ops = OpsCounter::default();
        for _ in 0..cfg.leakage_targets_per_curve {
            let k = rng_p3_leak.range(1, inst.order);
            let q = inst.curve.scalar_mul(k, inst.gen, &mut ops);
            let Point::Affine(qx, qy) = q else {
                continue;
            };
            total_cold_targets += 1;

            for &ell in &cfg.leakage_primes {
                let y_mod = (k % ell) as usize;
                let bin_lab = if ell == 2 {
                    y_mod == 1
                } else {
                    y_mod < (ell as usize) / 2
                };
                let val = if ell == 2 {
                    mod_mul_raw(2, qy, p)
                } else {
                    psi[ell as usize].eval(qx, p, &mut ops)
                };
                let score = val as f64 / p as f64;
                let x_bin = ((val as u128 * kb as u128) / p as u128) as usize;
                let leg = legendre_raw(val, p);
                let leg_bin = usize::from(leg == 1);
                let leg_score = if leg == 1 { 1.0 } else { 0.0 };

                let a_val = accum.get_mut(&("psi_val".to_string(), ell)).unwrap();
                a_val.scores.push(score);
                a_val.bin_labels.push(bin_lab);
                a_val.x_bins.push(x_bin.min(kb - 1));
                a_val.y_mod.push(y_mod);

                let a_leg = accum.get_mut(&("psi_leg".to_string(), ell)).unwrap();
                a_leg.scores.push(leg_score);
                a_leg.bin_labels.push(bin_lab);
                a_leg.x_bins.push(leg_bin);
                a_leg.y_mod.push(y_mod);

                if ell >= 5 {
                    if let Some(hk) = kmap.get(&ell) {
                        let hv = hk.eval(qx, p, &mut ops);
                        let h_score = hv as f64 / p as f64;
                        let h_xbin = ((hv as u128 * kb as u128) / p as u128) as usize;
                        let h_leg = legendre_raw(hv, p);
                        let h_lbin = usize::from(h_leg == 1);
                        let h_lscore = if h_leg == 1 { 1.0 } else { 0.0 };

                        let ahv = accum.get_mut(&("h_val".to_string(), ell)).unwrap();
                        ahv.scores.push(h_score);
                        ahv.bin_labels.push(bin_lab);
                        ahv.x_bins.push(h_xbin.min(kb - 1));
                        ahv.y_mod.push(y_mod);

                        let ahl = accum.get_mut(&("h_leg".to_string(), ell)).unwrap();
                        ahl.scores.push(h_lscore);
                        ahl.bin_labels.push(bin_lab);
                        ahl.x_bins.push(h_lbin);
                        ahl.y_mod.push(y_mod);
                    }
                }
            }
        }
    }

    let mut leak_cells_json = Vec::new();
    let mut min_auc = 1.0f64;
    let mut max_auc = 0.0f64;
    let mut max_mi_bc = 0.0f64;
    let mut cell_keys: Vec<(String, u64)> = accum.keys().cloned().collect();
    cell_keys.sort_by(|a, b| a.1.cmp(&b.1).then_with(|| a.0.cmp(&b.0)));

    for key in &cell_keys {
        let acc = &accum[key];
        let auc = roc_auc(&acc.scores, &acc.bin_labels);
        let (mi_pl, mi_bc, mi_norm) =
            mutual_info_discrete(&acc.x_bins, &acc.y_mod, acc.kx, acc.ky);
        if auc < min_auc {
            min_auc = auc;
        }
        if auc > max_auc {
            max_auc = auc;
        }
        if mi_bc > max_mi_bc {
            max_mi_bc = mi_bc;
        }
        leak_cells_json.push(format!(
            "{{\"observable\":\"{}\",\"ell\":{},\"n\":{},\"auc\":{:.6},\"mi_plugin_bits\":{:.6},\"mi_bc_bits\":{:.6},\"mi_norm\":{:.6}}}",
            key.0, key.1, acc.scores.len(), auc, mi_pl, mi_bc, mi_norm
        ));
    }

    eprintln!(
        "[Panel 3] Disjointness {}/168 (0 roots on E, {} on twist) | Velu Elkies {} pairs ({}/{} checks 100%) | Leakage n={} AUC=[{:.5}, {:.5}] max MI_bc={:.6} bits",
        disj_zero_root_pairs,
        disj_fp_roots_on_twist,
        velu_pairs,
        velu_dlp_preserved_ok,
        velu_total_point_checks,
        total_cold_targets,
        min_auc,
        max_auc,
        max_mi_bc
    );

    // =========================================================================
    // PANEL 4B: Live ECDLP Benchmarks on 28 Cold Curves (12..18b, 112 solves/arm)
    // =========================================================================
    let mut rng_p4_t = SplitMix64::new(cfg.streams["panel4_ecdlp_targets"]);
    let mut rng_p4_w = SplitMix64::new(cfg.streams["panel4_rho_walks"]);

    let mut p4b_rows_json = Vec::new();
    let mut rho_verified_total = 0usize;
    let mut elkies_rho_verified_total = 0usize;
    let mut divpoly_rho_verified_total = 0usize;

    let mut xs_p4_log2_n = Vec::new();
    let mut ys_p4_rho_ops30 = Vec::new();
    let mut ys_p4_elk_ops30 = Vec::new();
    let mut ys_p4_elk_walk_ops30 = Vec::new();
    let mut ys_p4_div_ops30 = Vec::new();
    let mut ys_p4_div_fmul = Vec::new();
    let mut ys_p4_rho_fmul = Vec::new();

    let mut elk_ops30_ratios = Vec::new();
    let mut elk_steps_ratios = Vec::new();
    let mut div_fmul_ratios = Vec::new();
    let mut div_ops30_ratios = Vec::new();
    let mut elkies_slower_curves = 0usize;
    let mut divpoly_fmul_gt_2x_curves = 0usize;

    for (ci, inst) in cold_curves.iter().enumerate() {
        let (elk_ell, _) = &curve_first_elkies[ci];
        let psi = &curve_psi_tables[ci];

        let mut sum_rho_ops30 = 0u64;
        let mut sum_rho_fmul = 0u64;
        let mut sum_rho_steps = 0u64;
        let mut sum_rho_ms = 0.0f64;

        let mut sum_elk_ops30 = 0u64;
        let mut sum_elk_walk_ops30 = 0u64;
        let mut sum_elk_steps = 0u64;
        let mut sum_elk_ms = 0.0f64;

        let mut sum_div_ops30 = 0u64;
        let mut sum_div_fmul = 0u64;
        let mut sum_div_steps = 0u64;
        let mut sum_div_ms = 0.0f64;

        for _s in 0..cfg.rho_seeds_per_curve {
            let k_secret = rng_p4_t.range(2, inst.order - 1);
            let mut setup_ops = OpsCounter::default();
            let q_pt = inst.curve.scalar_mul(k_secret, inst.gen, &mut setup_ops);
            let walk_seed = rng_p4_w.next_u64();

            // Arm 1: pollard_rho_w16_neg
            let t0 = Instant::now();
            let r1 = pollard_rho_w16_neg(&inst.curve, inst.gen, q_pt, inst.order, walk_seed, None);
            let ms1 = t0.elapsed().as_secs_f64() * 1000.0;
            assert!(r1.verified && r1.k == k_secret);
            rho_verified_total += 1;
            sum_rho_ops30 += r1.ops.ops30();
            sum_rho_fmul += r1.ops.fmul;
            sum_rho_steps += r1.steps;
            sum_rho_ms += ms1;

            // Arm 2: elkies_isogeny_pushforward_rho (charge full Elkies kernel + Velu + pushforward + rho)
            let t1 = Instant::now();
            let mut pre_ops = OpsCounter::default();
            let (_, hk) = extract_first_elkies_kernel(&inst.curve, inst.trace, *elk_ell, &mut pre_ops)
                .expect("Elkies kernel must exist");
            let iso = VeluIsogeny::from_kernel(&inst.curve, &hk, &mut pre_ops);
            let g_dst = iso.eval_point(inst.gen, &mut pre_ops);
            let q_dst = iso.eval_point(q_pt, &mut pre_ops);
            let r2 = pollard_rho_w16_neg(&iso.dst, g_dst, q_dst, inst.order, walk_seed, None);
            let ms2 = t1.elapsed().as_secs_f64() * 1000.0;
            let ok2 = r2.verified
                && r2.k == k_secret
                && inst.curve.scalar_mul(r2.k, inst.gen, &mut setup_ops) == q_pt;
            assert!(ok2);
            elkies_rho_verified_total += 1;
            let mut tot_elk_ops = pre_ops;
            tot_elk_ops.add_assign(r2.ops);
            sum_elk_ops30 += tot_elk_ops.ops30();
            sum_elk_walk_ops30 += r2.ops.ops30();
            sum_elk_steps += r2.steps;
            sum_elk_ms += ms2;

            // Arm 3: divpoly_guided_rho_w16 (psi_3 and psi_5 partition selection charged honestly in fmul)
            let t2 = Instant::now();
            let r3 = pollard_rho_w16_neg(
                &inst.curve,
                inst.gen,
                q_pt,
                inst.order,
                walk_seed,
                Some((&psi[3], &psi[5])),
            );
            let ms3 = t2.elapsed().as_secs_f64() * 1000.0;
            assert!(r3.verified && r3.k == k_secret);
            divpoly_rho_verified_total += 1;
            sum_div_ops30 += r3.ops.ops30();
            sum_div_fmul += r3.ops.fmul;
            sum_div_steps += r3.steps;
            sum_div_ms += ms3;
        }

        let spc = cfg.rho_seeds_per_curve as f64;
        let m_rho_ops30 = sum_rho_ops30 as f64 / spc;
        let m_rho_fmul = sum_rho_fmul as f64 / spc;
        let m_rho_steps = sum_rho_steps as f64 / spc;
        let m_elk_ops30 = sum_elk_ops30 as f64 / spc;
        let m_elk_walk_ops30 = sum_elk_walk_ops30 as f64 / spc;
        let m_elk_steps = sum_elk_steps as f64 / spc;
        let m_div_ops30 = sum_div_ops30 as f64 / spc;
        let m_div_fmul = sum_div_fmul as f64 / spc;
        let m_div_steps = sum_div_steps as f64 / spc;

        let elk_ratio = m_elk_ops30 / m_rho_ops30;
        let elk_step_ratio = m_elk_steps / m_rho_steps;
        let div_fmul_ratio = m_div_fmul / m_rho_fmul;
        let div_ops30_ratio = m_div_ops30 / m_rho_ops30;
        if elk_ratio > 1.0 {
            elkies_slower_curves += 1;
        }
        if div_fmul_ratio > 2.0 {
            divpoly_fmul_gt_2x_curves += 1;
        }
        elk_ops30_ratios.push(elk_ratio);
        elk_steps_ratios.push(elk_step_ratio);
        div_fmul_ratios.push(div_fmul_ratio);
        div_ops30_ratios.push(div_ops30_ratio);

        xs_p4_log2_n.push((inst.order as f64).log2());
        ys_p4_rho_ops30.push(m_rho_ops30.log2());
        ys_p4_elk_ops30.push(m_elk_ops30.log2());
        ys_p4_elk_walk_ops30.push(m_elk_walk_ops30.log2());
        ys_p4_div_ops30.push(m_div_ops30.log2());
        ys_p4_div_fmul.push(m_div_fmul.log2());
        ys_p4_rho_fmul.push(m_rho_fmul.log2());

        p4b_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"elkies_ell\":{},\"rho_ops30\":{:.2},\"rho_fmul\":{:.2},\"rho_steps\":{:.2},\"rho_ms\":{:.4},\"elkies_rho_ops30\":{:.2},\"elkies_rho_steps\":{:.2},\"elkies_rho_ms\":{:.4},\"elkies_ops30_ratio\":{:.4},\"divpoly_rho_ops30\":{:.2},\"divpoly_rho_fmul\":{:.2},\"divpoly_rho_steps\":{:.2},\"divpoly_rho_ms\":{:.4},\"divpoly_fmul_ratio\":{:.4},\"divpoly_ops30_ratio\":{:.4}}}",
            ci,
            inst.bits,
            inst.curve.p,
            inst.order,
            elk_ell,
            m_rho_ops30,
            m_rho_fmul,
            m_rho_steps,
            sum_rho_ms / spc,
            m_elk_ops30,
            m_elk_steps,
            sum_elk_ms / spc,
            elk_ratio,
            m_div_ops30,
            m_div_fmul,
            m_div_steps,
            sum_div_ms / spc,
            div_fmul_ratio,
            div_ops30_ratio
        ));
    }

    let ols_p4_rho = ols_fit(&xs_p4_log2_n, &ys_p4_rho_ops30);
    let ols_p4_elk = ols_fit(&xs_p4_log2_n, &ys_p4_elk_ops30);
    let ols_p4_elk_walk = ols_fit(&xs_p4_log2_n, &ys_p4_elk_walk_ops30);
    let ols_p4_div = ols_fit(&xs_p4_log2_n, &ys_p4_div_ops30);
    let ols_p4_div_fmul = ols_fit(&xs_p4_log2_n, &ys_p4_div_fmul);
    let ols_p4_rho_fmul = ols_fit(&xs_p4_log2_n, &ys_p4_rho_fmul);

    let mean_elk_ops30_ratio = elk_ops30_ratios.iter().sum::<f64>() / elk_ops30_ratios.len() as f64;
    let min_elk_ops30_ratio = elk_ops30_ratios.iter().copied().fold(f64::INFINITY, f64::min);
    let mean_elk_steps_ratio = elk_steps_ratios.iter().sum::<f64>() / elk_steps_ratios.len() as f64;
    let mean_div_fmul_ratio = div_fmul_ratios.iter().sum::<f64>() / div_fmul_ratios.len() as f64;
    let min_div_fmul_ratio = div_fmul_ratios.iter().copied().fold(f64::INFINITY, f64::min);
    let mean_div_ops30_ratio = div_ops30_ratios.iter().sum::<f64>() / div_ops30_ratios.len() as f64;

    let wall_total_s = t_total.elapsed().as_secs_f64();

    eprintln!(
        "[Panel 4B] Cold ECDLP 336/336 verified | rho={:.4} elkies_total={:.4} elkies_walk={:.4} (ratio {:.3}x) divpoly_rho={:.4} (fmul ratio {:.2}x, min {:.2}x) | total {:.3}s",
        ols_p4_rho.slope,
        ols_p4_elk.slope,
        ols_p4_elk_walk.slope,
        mean_elk_ops30_ratio,
        ols_p4_div.slope,
        mean_div_fmul_ratio,
        min_div_fmul_ratio,
        wall_total_s
    );

    // Emit clean JSON output
    let xover_scan_str = xover_bits_vs_scan_ops30
        .map(|v| v.to_string())
        .unwrap_or_else(|| "null".to_string());
    let xover_fbsgs_str = xover_bits_vs_fbsgs_ops30
        .map(|v| v.to_string())
        .unwrap_or_else(|| "null".to_string());
    let xover_wall_str = xover_bits_vs_scan_wall
        .map(|v| v.to_string())
        .unwrap_or_else(|| "null".to_string());

    let json = format!(
        "{{\n\
  \"study_id\": \"{}\",\n\
  \"wall_total_s\": {:.4},\n\
  \"panel1_summary\": {{\n\
    \"core_curves_12_22\": {},\n\
    \"schoof_exact_12_22\": {},\n\
    \"total_curves_12_30\": {},\n\
    \"schoof_exact_12_30\": {},\n\
    \"elkies_pairs_12_22\": {},\n\
    \"atkin_pairs_12_22\": {},\n\
    \"ramified_pairs_12_22\": {},\n\
    \"elkies_vieta_verified\": {},\n\
    \"elkies_cz_verified\": {},\n\
    \"elkies_sea_trace_verified\": {},\n\
    \"mean_sea_elkies_ops30_speedup\": {:.4},\n\
    \"atkin_cz_verified\": {},\n\
    \"ols_schoof_ops30_12_22\": {},\n\
    \"ols_schoof_ops30_12_30\": {},\n\
    \"ols_schoof_fmul_12_30\": {},\n\
    \"ols_hasse_scan_ops30_12_30\": {},\n\
    \"ols_full_bsgs_ops30_12_30\": {},\n\
    \"ols_hasse_bsgs_ops30_12_30\": {},\n\
    \"crossover_bits_ops30_vs_hasse_scan\": {},\n\
    \"crossover_bits_ops30_vs_full_bsgs\": {},\n\
    \"crossover_bits_wall_vs_hasse_scan\": {},\n\
    \"extrapolated_xover_bits_vs_hasse_scan\": {:.2},\n\
    \"extrapolated_xover_bits_vs_full_bsgs\": {:.2},\n\
    \"max_speedup_schoof_vs_hasse_scan_ops30\": {:.4},\n\
    \"max_speedup_schoof_vs_full_bsgs_ops30\": {:.4}\n\
  }},\n\
  \"panel2_summary\": {{\n\
    \"total_curves\": {},\n\
    \"ph_verified\": {},\n\
    \"rho_verified\": {},\n\
    \"cofactor_pairs\": {},\n\
    \"cofactor_exact_matches\": {},\n\
    \"cofactor_total_targets\": {},\n\
    \"mean_mi_norm\": {:.6},\n\
    \"min_mi_norm\": {:.6},\n\
    \"mean_binary_auc\": {:.6},\n\
    \"ols_ph_ops30\": {},\n\
    \"ols_rho_ops30\": {},\n\
    \"speedup_16_20b_min\": {:.4},\n\
    \"speedup_16_20b_max\": {:.4},\n\
    \"speedup_20b_mean\": {:.4}\n\
  }},\n\
  \"panel3_summary\": {{\n\
    \"total_cold_curves\": {},\n\
    \"disjointness_pairs\": {},\n\
    \"disjointness_zero_root_pairs\": {},\n\
    \"disjointness_total_roots_on_e\": {},\n\
    \"disjointness_fp_roots_on_twist\": {},\n\
    \"velu_elkies_pairs\": {},\n\
    \"velu_elkies_isogenies_357\": {},\n\
    \"velu_total_point_checks\": {},\n\
    \"velu_on_curve_ok\": {},\n\
    \"velu_order_invariant_ok\": {},\n\
    \"velu_schoof_order_ok\": {},\n\
    \"velu_dlp_preserved_ok\": {},\n\
    \"leakage_total_targets\": {},\n\
    \"leakage_min_auc\": {:.6},\n\
    \"leakage_max_auc\": {:.6},\n\
    \"leakage_max_mi_bc_bits\": {:.6}\n\
  }},\n\
  \"panel4b_summary\": {{\n\
    \"total_curves\": {},\n\
    \"solves_per_arm\": {},\n\
    \"rho_verified\": {},\n\
    \"elkies_rho_verified\": {},\n\
    \"divpoly_rho_verified\": {},\n\
    \"ols_rho_ops30\": {},\n\
    \"ols_rho_fmul\": {},\n\
    \"ols_elkies_rho_ops30\": {},\n\
    \"ols_elkies_walk_ops30\": {},\n\
    \"ols_divpoly_rho_ops30\": {},\n\
    \"ols_divpoly_rho_fmul\": {},\n\
    \"mean_elkies_ops30_ratio\": {:.6},\n\
    \"min_elkies_ops30_ratio\": {:.6},\n\
    \"mean_elkies_steps_ratio\": {:.6},\n\
    \"mean_divpoly_fmul_ratio\": {:.6},\n\
    \"min_divpoly_fmul_ratio\": {:.6},\n\
    \"mean_divpoly_ops30_ratio\": {:.6},\n\
    \"elkies_slower_curves\": {},\n\
    \"divpoly_fmul_gt_2x_curves\": {}\n\
  }},\n\
  \"panel1_rows\": [\n    {}\n  ],\n\
  \"panel2_rows\": [\n    {}\n  ],\n\
  \"panel3_leakage_cells\": [\n    {}\n  ],\n\
  \"panel4b_rows\": [\n    {}\n  ]\n\
}}\n",
        cfg.study_id,
        wall_total_s,
        cfg.panel1_curve_bits.len(),
        p1_12_22_exact,
        pc_curves.len(),
        p1_all_exact,
        elkies_pairs_12_22,
        atkin_pairs_12_22,
        ramified_pairs_12_22,
        elkies_vieta_ok,
        elkies_cz_ok,
        elkies_sea_trace_ok,
        mean_sea_elkies_speedup,
        atkin_cz_ok,
        fmt_ols_json(&ols_schoof_12_22),
        fmt_ols_json(&ols_schoof_12_30),
        fmt_ols_json(&ols_schoof_fmul_12_30),
        fmt_ols_json(&ols_scan_12_30),
        fmt_ols_json(&ols_fbsgs_12_30),
        fmt_ols_json(&ols_hbsgs_12_30),
        xover_scan_str,
        xover_fbsgs_str,
        xover_wall_str,
        est_xover_hasse_scan_bits,
        est_xover_full_bsgs_bits,
        max_speedup_scan_ops30,
        max_speedup_fbsgs_ops30,
        cfg.panel2_composite_bits.len(),
        p2_ph_verified,
        p2_rho_verified,
        p2_cof_pairs,
        p2_cof_exact,
        p2_cof_total,
        mean_mi_norm,
        min_mi_norm,
        mean_bin_auc,
        fmt_ols_json(&ols_p2_ph),
        fmt_ols_json(&ols_p2_rho),
        sp16_min,
        sp16_max,
        sp20_mean,
        cold_curves.len(),
        disj_pairs,
        disj_zero_root_pairs,
        disj_total_roots_on_e,
        disj_fp_roots_on_twist,
        velu_pairs,
        velu_isogenies_357,
        velu_total_point_checks,
        velu_on_curve_ok,
        velu_order_inv_ok,
        velu_schoof_order_ok,
        velu_dlp_preserved_ok,
        total_cold_targets,
        min_auc,
        max_auc,
        max_mi_bc,
        cold_curves.len(),
        cold_curves.len() * cfg.rho_seeds_per_curve,
        rho_verified_total,
        elkies_rho_verified_total,
        divpoly_rho_verified_total,
        fmt_ols_json(&ols_p4_rho),
        fmt_ols_json(&ols_p4_rho_fmul),
        fmt_ols_json(&ols_p4_elk),
        fmt_ols_json(&ols_p4_elk_walk),
        fmt_ols_json(&ols_p4_div),
        fmt_ols_json(&ols_p4_div_fmul),
        mean_elk_ops30_ratio,
        min_elk_ops30_ratio,
        mean_elk_steps_ratio,
        mean_div_fmul_ratio,
        min_div_fmul_ratio,
        mean_div_ops30_ratio,
        elkies_slower_curves,
        divpoly_fmul_gt_2x_curves,
        p1_rows_json.join(",\n    "),
        p2_rows_json.join(",\n    "),
        leak_cells_json.join(",\n    "),
        p4b_rows_json.join(",\n    "),
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create out dir");
    }
    fs::write(&out_path, json).expect("failed to write results.json");
}
