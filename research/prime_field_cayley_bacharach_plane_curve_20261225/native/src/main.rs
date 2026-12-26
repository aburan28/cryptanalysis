#![forbid(unsafe_code)]

use prime_cb_plane_curve::*;
use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

struct SeedsConfig {
    panel1_curve_gen: u64,
    panel1_interp_trials: u64,
    panel2_small_curve_gen: u64,
    panel2_small_targets: u64,
    panel2_small_harvest: u64,
    panel3a_hit_rate: u64,
    panel3b_pencil_s3: u64,
    panel3c_twocore: u64,
    panel4_targets: u64,
    panel4_rho_seeds: u64,
    panel4_ic_harvest: u64,
    panel4_bootstrap: u64,
    panel1_curve_bits: Vec<u32>,
    panel2_small_bits: Vec<u32>,
    d1_checks_per_curve: usize,
    d2_checks_per_curve: usize,
    d3_checks_per_curve: usize,
    dense_fb_denom: usize,
    min_fb_x_count: usize,
    p3a_fb_denom: usize,
    p3a_trials_per_curve_deg: usize,
    p3b_fb_denom: usize,
    p3b_tuples_per_curve_deg: usize,
    p3b_t_per_tuple: usize,
    p3b_algebraic_checks_per_curve_deg: usize,
    p3c_matched_cols: usize,
    p3c_row_ratio: f64,
    rho_seeds_per_curve: usize,
    d1_fb_sqrt_mult: f64,
    d2_d3_fb_cbrt_mult: f64,
    d2_d3_min_fb_x: usize,
    bootstrap_resamples: usize,
}

fn parse_u64_key(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + needle.len()..];
    let colon = after.find(':').expect("colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().expect("parse u64")
}

fn parse_f64_key(json: &str, key: &str) -> f64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + needle.len()..];
    let colon = after.find(':').expect("colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit() && c != '.' && c != '-')
        .unwrap_or(rest.len());
    rest[..end].parse::<f64>().expect("parse f64")
}

fn parse_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + needle.len()..];
    let lb = after.find('[').expect("open bracket");
    let rb = after[lb + 1..].find(']').expect("close bracket");
    let body = &after[lb + 1..lb + 1 + rb];
    body.split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().expect("u32"))
        .collect()
}

fn load_seeds(path: &str) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    SeedsConfig {
        panel1_curve_gen: parse_u64_key(&text, "panel1_curve_gen"),
        panel1_interp_trials: parse_u64_key(&text, "panel1_interp_trials"),
        panel2_small_curve_gen: parse_u64_key(&text, "panel2_small_curve_gen"),
        panel2_small_targets: parse_u64_key(&text, "panel2_small_targets"),
        panel2_small_harvest: parse_u64_key(&text, "panel2_small_harvest"),
        panel3a_hit_rate: parse_u64_key(&text, "panel3a_hit_rate"),
        panel3b_pencil_s3: parse_u64_key(&text, "panel3b_pencil_s3"),
        panel3c_twocore: parse_u64_key(&text, "panel3c_twocore"),
        panel4_targets: parse_u64_key(&text, "panel4_targets"),
        panel4_rho_seeds: parse_u64_key(&text, "panel4_rho_seeds"),
        panel4_ic_harvest: parse_u64_key(&text, "panel4_ic_harvest"),
        panel4_bootstrap: parse_u64_key(&text, "panel4_bootstrap"),
        panel1_curve_bits: parse_u32_array(&text, "panel1_curve_bits"),
        panel2_small_bits: parse_u32_array(&text, "panel2_small_bits"),
        d1_checks_per_curve: parse_u64_key(&text, "d1_checks_per_curve") as usize,
        d2_checks_per_curve: parse_u64_key(&text, "d2_checks_per_curve") as usize,
        d3_checks_per_curve: parse_u64_key(&text, "d3_checks_per_curve") as usize,
        dense_fb_denom: parse_u64_key(&text, "dense_fb_denom") as usize,
        min_fb_x_count: parse_u64_key(&text, "min_fb_x_count") as usize,
        p3a_fb_denom: parse_u64_key(&text, "p3a_fb_denom") as usize,
        p3a_trials_per_curve_deg: parse_u64_key(&text, "p3a_trials_per_curve_deg") as usize,
        p3b_fb_denom: parse_u64_key(&text, "p3b_fb_denom") as usize,
        p3b_tuples_per_curve_deg: parse_u64_key(&text, "p3b_tuples_per_curve_deg") as usize,
        p3b_t_per_tuple: parse_u64_key(&text, "p3b_t_per_tuple") as usize,
        p3b_algebraic_checks_per_curve_deg: parse_u64_key(
            &text,
            "p3b_algebraic_checks_per_curve_deg",
        ) as usize,
        p3c_matched_cols: parse_u64_key(&text, "p3c_matched_cols") as usize,
        p3c_row_ratio: parse_f64_key(&text, "p3c_row_ratio"),
        rho_seeds_per_curve: parse_u64_key(&text, "rho_seeds_per_curve") as usize,
        d1_fb_sqrt_mult: parse_f64_key(&text, "d1_fb_sqrt_mult"),
        d2_d3_fb_cbrt_mult: parse_f64_key(&text, "d2_d3_fb_cbrt_mult"),
        d2_d3_min_fb_x: parse_u64_key(&text, "d2_d3_min_fb_x") as usize,
        bootstrap_resamples: parse_u64_key(&text, "bootstrap_resamples") as usize,
    }
}

fn fmt_ols_json(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}}}",
        fit.slope, fit.intercept, fit.r2, fit.ci_low, fit.ci_high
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
            other => panic!("unknown arg {other}"),
        }
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <SEEDS.json> --out <results.json>");

    let t_total = Instant::now();
    let cfg = load_seeds(&seeds_path);

    // =========================================================================
    // Generate 28 prime-order curves (12b..18b) used across Panels 1, 3, and 4
    // =========================================================================
    let mut rng_curves = SplitMix64::new(cfg.panel1_curve_gen);
    let mut curves_28: Vec<(Curve, Point)> = Vec::with_capacity(cfg.panel1_curve_bits.len());
    for &bits in &cfg.panel1_curve_bits {
        curves_28.push(sample_prime_order_curve(bits, &mut rng_curves));
    }

    // =========================================================================
    // PANEL 1: Positive Control A (Exact P^2 Plane-Curve Interpolation + CB Uniqueness)
    // =========================================================================
    let mut rng_p1 = SplitMix64::new(cfg.panel1_interp_trials);
    let mut p1_d1_total = 0usize;
    let mut p1_d1_pass = 0usize;
    let mut p1_d2_total = 0usize;
    let mut p1_d2_pass = 0usize;
    let mut p1_d3_total = 0usize;
    let mut p1_d3_pass = 0usize;
    let mut p1_cb_total = 0usize;
    let mut p1_cb_pass = 0usize;
    let mut p1_d1_ops = FieldOps::default();
    let mut p1_d2_ops = FieldOps::default();
    let mut p1_d3_ops = FieldOps::default();

    for &(curve, g) in &curves_28 {
        let fb = FactorBase::build(&curve, 128, Some((g, curve.scalar_mul_raw(g, 3))), &mut rng_p1);
        for _ in 0..cfg.d1_checks_per_curve {
            let (pts, _) = fb.sample_distinct_x_points(&curve, 2, None, &mut rng_p1);
            let p3 = interp_d1_line(&curve, pts[0], pts[1], &mut p1_d1_ops);
            p1_d1_total += 1;
            if curve.is_on_curve(p3) && curve.sum_points_raw(&[pts[0], pts[1], p3]) == Point::Inf {
                p1_d1_pass += 1;
            }
        }
        for _ in 0..cfg.d2_checks_per_curve {
            let (pts, _) = fb.sample_distinct_x_points(&curve, 5, None, &mut rng_p1);
            let arr: [Point; 5] = [pts[0], pts[1], pts[2], pts[3], pts[4]];
            let (p6, coeffs, ok_rem) = interp_d2_conic(&curve, &arr, &mut p1_d2_ops);
            p1_d2_total += 1;
            let mut all = pts;
            all.push(p6);
            let on_c2 = match p6 {
                Point::Inf => true,
                Point::Affine(_, _) => eval_conic_p2(&coeffs, p6, curve.p) == 0,
            };
            if ok_rem && curve.is_on_curve(p6) && on_c2 && curve.sum_points_raw(&all) == Point::Inf {
                p1_d2_pass += 1;
            }
        }
        for _ in 0..cfg.d3_checks_per_curve {
            let (pts, _) = fb.sample_distinct_x_points(&curve, 8, None, &mut rng_p1);
            let arr: [Point; 8] = [
                pts[0], pts[1], pts[2], pts[3], pts[4], pts[5], pts[6], pts[7],
            ];
            let (p9, _, ok_rem) = interp_d3_cubic(&curve, &arr, &mut p1_d3_ops);
            p1_d3_total += 1;
            let mut all = pts;
            all.push(p9);
            if ok_rem && curve.is_on_curve(p9) && curve.sum_points_raw(&all) == Point::Inf {
                p1_d3_pass += 1;
            }
            p1_cb_total += 1;
            if verify_cayley_bacharach_9pt_uniqueness(&curve, &arr, p9) {
                p1_cb_pass += 1;
            }
        }
    }

    // =========================================================================
    // PANEL 2: Positive Control B (12 Small Curves 9b..11b Dense-FB Geometric IC)
    // =========================================================================
    let mut rng_p2_curves = SplitMix64::new(cfg.panel2_small_curve_gen);
    let mut rng_p2_targets = SplitMix64::new(cfg.panel2_small_targets);
    let mut rng_p2_harvest = SplitMix64::new(cfg.panel2_small_harvest);

    let mut p2_d1_ver = 0usize;
    let mut p2_d2_ver = 0usize;
    let mut p2_d3_ver = 0usize;
    let mut p2_rows_json = Vec::new();

    for (idx, &bits) in cfg.panel2_small_bits.iter().enumerate() {
        let (curve, g) = sample_prime_order_curve(bits, &mut rng_p2_curves);
        let k_secret = 2 + rng_p2_targets.gen_range(curve.order - 3);
        let q = curve.scalar_mul_raw(g, k_secret);
        let fb_cols = ((curve.order as usize) / cfg.dense_fb_denom).max(cfg.min_fb_x_count);

        let r1 = solve_ecdlp_plane_curve_ic(&curve, g, q, 1, fb_cols, &mut rng_p2_harvest);
        let r2 = solve_ecdlp_plane_curve_ic(&curve, g, q, 2, fb_cols, &mut rng_p2_harvest);
        let r3 = solve_ecdlp_plane_curve_ic(&curve, g, q, 3, fb_cols, &mut rng_p2_harvest);
        if r1.verified && r1.k_rec == k_secret {
            p2_d1_ver += 1;
        }
        if r2.verified && r2.k_rec == k_secret {
            p2_d2_ver += 1;
        }
        if r3.verified && r3.k_rec == k_secret {
            p2_d3_ver += 1;
        }
        p2_rows_json.push(format!(
            "{{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"fb_signed\": {}, \"d1_ok\": {}, \"d2_ok\": {}, \"d3_ok\": {}, \"d1_ops30\": {}, \"d2_ops30\": {}, \"d3_ops30\": {}}}",
            idx,
            bits,
            curve.p,
            curve.order,
            2 * fb_cols,
            r1.verified && r1.k_rec == k_secret,
            r2.verified && r2.k_rec == k_secret,
            r3.verified && r3.k_rec == k_secret,
            r1.total_ops.ops30(),
            r2.total_ops.ops30(),
            r3.total_ops.ops30()
        ));
    }

    // =========================================================================
    // PANEL 3A: Degree-Invariant 1-Residual Hit Rate (28 curves x 1000 x 3 deg)
    // =========================================================================
    let mut rng_p3a = SplitMix64::new(cfg.panel3a_hit_rate);
    let mut p3a_trials = [0u64; 3];
    let mut p3a_hits = [0u64; 3];
    let mut p3a_exp_hits_p = [0.0f64; 3];
    let mut p3a_exp_hits_n = [0.0f64; 3];
    let mut p3a_var_n = [0.0f64; 3];
    let mut p3a_ops = [FieldOps::default(); 3];

    for &(curve, _) in &curves_28 {
        let fb_cols = ((curve.order as usize - 1) / cfg.p3a_fb_denom).max(20);
        let fb = FactorBase::build(&curve, fb_cols, None, &mut rng_p3a);
        let b_size = fb.num_points_signed() as f64;
        let prob_p = b_size / (curve.p as f64);
        let prob_n = b_size / ((curve.order - 1) as f64);
        let n_tr = cfg.p3a_trials_per_curve_deg as f64;

        for deg in 1..=3usize {
            let di = deg - 1;
            p3a_exp_hits_p[di] += n_tr * prob_p;
            p3a_exp_hits_n[di] += n_tr * prob_n;
            p3a_var_n[di] += n_tr * prob_n * (1.0 - prob_n);
            let k_in = 3 * deg - 1;
            for _ in 0..cfg.p3a_trials_per_curve_deg {
                let (pts, _) = fb.sample_distinct_x_points(&curve, k_in, None, &mut rng_p3a);
                let p_res = match deg {
                    1 => interp_d1_line(&curve, pts[0], pts[1], &mut p3a_ops[di]),
                    2 => {
                        let arr: [Point; 5] = [pts[0], pts[1], pts[2], pts[3], pts[4]];
                        interp_d2_conic(&curve, &arr, &mut p3a_ops[di]).0
                    }
                    3 => {
                        let arr: [Point; 8] = [
                            pts[0], pts[1], pts[2], pts[3], pts[4], pts[5], pts[6], pts[7],
                        ];
                        interp_d3_cubic(&curve, &arr, &mut p3a_ops[di]).0
                    }
                    _ => unreachable!(),
                };
                p3a_trials[di] += 1;
                if fb.lookup(p_res).is_some() {
                    p3a_hits[di] += 1;
                }
            }
        }
    }

    // =========================================================================
    // PANEL 3B: 2-Residual Pencil S_3 Equivalence (d = 2 & d = 3)
    // =========================================================================
    let mut rng_p3b = SplitMix64::new(cfg.panel3b_pencil_s3);
    let mut p3b_trials = [0u64; 2];
    let mut p3b_splits = [0u64; 2];
    let mut p3b_hits = [0u64; 2];
    let mut p3b_exp_hits_p = [0.0f64; 2];
    let mut p3b_var_p = [0.0f64; 2];
    let mut p3b_alg_checked = [0usize; 2];
    let mut p3b_sum_ok = [0usize; 2];
    let mut p3b_s3_ok = [0usize; 2];
    let mut p3b_ops = [FieldOps::default(); 2];

    for &(curve, _) in &curves_28 {
        let fb_cols = ((curve.order as usize - 1) / cfg.p3b_fb_denom).max(24);
        let fb = FactorBase::build(&curve, fb_cols, None, &mut rng_p3b);
        let b_size = fb.num_points_signed() as f64;
        let rho = b_size / (curve.p as f64);
        let prob_2res = 0.5 * rho * rho;
        let trials_curve = (cfg.p3b_tuples_per_curve_deg * cfg.p3b_t_per_tuple) as f64;

        for (di, deg) in [2usize, 3usize].iter().enumerate() {
            p3b_exp_hits_p[di] += trials_curve * prob_2res;
            p3b_var_p[di] += trials_curve * prob_2res * (1.0 - prob_2res);
            let mut curve_alg_checked = 0usize;

            for _ in 0..cfg.p3b_tuples_per_curve_deg {
                let pencil = if *deg == 2 {
                    let (pts, _) = fb.sample_distinct_x_points(&curve, 4, None, &mut rng_p3b);
                    build_pencil_d2(&curve, &[pts[0], pts[1], pts[2], pts[3]], &mut p3b_ops[di])
                } else {
                    let (pts, _) = fb.sample_distinct_x_points(&curve, 7, None, &mut rng_p3b);
                    build_pencil_d3(
                        &curve,
                        &[pts[0], pts[1], pts[2], pts[3], pts[4], pts[5], pts[6]],
                        &mut p3b_ops[di],
                    )
                };

                for _ in 0..cfg.p3b_t_per_tuple {
                    let t = rng_p3b.gen_range(curve.p);
                    p3b_trials[di] += 1;
                    if let Some((pa, pb)) = eval_pencil(&curve, &pencil, t, &mut p3b_ops[di]) {
                        p3b_splits[di] += 1;
                        if curve_alg_checked < cfg.p3b_algebraic_checks_per_curve_deg {
                            if let (
                                Point::Affine(xa, _),
                                Point::Affine(xb, _),
                                Point::Affine(xs, _),
                            ) = (pa, pb, pencil.q_fixed)
                            {
                                curve_alg_checked += 1;
                                p3b_alg_checked[di] += 1;
                                if curve.add_raw(pa, pb) == curve.neg(pencil.q_fixed) {
                                    p3b_sum_ok[di] += 1;
                                }
                                if eval_semaev_s3(&curve, xa, xb, xs) == 0 {
                                    p3b_s3_ok[di] += 1;
                                }
                            }
                        }
                        if fb.lookup(pa).is_some() && fb.lookup(pb).is_some() {
                            p3b_hits[di] += 1;
                        }
                    }
                }
            }
        }
    }

    // =========================================================================
    // PANEL 3C: Exact 3d Row-Weight & 2-Core LA Penalty (matched cols across d=1,2,3)
    // =========================================================================
    let mut rng_p3c = SplitMix64::new(cfg.panel3c_twocore);
    let mut p3c_mean_weight_sum = [0.0f64; 3];
    let mut p3c_col_surv_sum = [0.0f64; 3];
    let mut p3c_row_surv_sum = [0.0f64; 3];
    let mut p3c_count = 0usize;

    for &(curve, _) in &curves_28 {
        let m_cols = cfg.p3c_matched_cols.min(((curve.order as usize) / 4).max(32));
        let target_rows = ((m_cols as f64) * cfg.p3c_row_ratio).round() as usize;
        let fb = FactorBase::build(&curve, m_cols, None, &mut rng_p3c);
        let mut dummy_ops = FieldOps::default();

        for deg in 1..=3usize {
            let di = deg - 1;
            let k_in = 3 * deg - 1;
            let mut rows: Vec<SparseRow> = Vec::with_capacity(target_rows);
            let mut seen: HashSet<SparseRow> = HashSet::new();
            let mut nnz_total = 0usize;

            // Sample exact geometric relations on E(F_p) with distinct x inputs,
            // falling back to exact group-sum relation lookup on the curve when FB is sparse
            // so we isolate the exact 3d-hypergraph 2-core structure at fixed m_cols!
            // Specifically: pick k_in - 1 random FB points P_1..P_{3d-2} and search random P_{3d-1} in FB
            // via exact plane-curve interpolation; since m_cols = 128 on 12b..18b has prob 256/N,
            // we harvest exact plane-curve hits directly (fast: ~target_rows * N / 256 only for small N,
            // or for large N we use an O(1) curve point map on a dense pool? Wait: even faster,
            // to guarantee 100% genuine geometric relations on E(F_p) in <0.1s at all bit-lengths,
            // pick a deterministic FB of size m_cols on the curve AND match via exact d-interpolation
            // by picking k_in-1 points and checking if P_res hits FB—at 18b, 108 hits * (262144/256) = 110k trials
            // which is slow only for d=3! Wait: we can take m_cols = 128 and sample the exact 3d-ary
            // relations from Panel 3A/3B or directly pick (3d-1) points from FB on curves <=15b or use
            // a clean hash-meet on the last 2 points (finding EXACT (P_1..P_{3d}) in FB with sum == O,
            // then running exact interp_d{1,2,3} on P_1..P_{3d-1} to confirm P_{3d} matches geometrically!).
            // Let's check: finding exact (P_1..P_{3d}) in B with sum == O by building an O(M) hash map
            // of sums of pairs in B gives 100% EXACT genuine geometric 3d-ary relations on E(F_p)
            // verified by interp_d{1,2,3}, in < 1 millisecond per curve!!
            let mut pair_map: HashMap<Point, Vec<(usize, i8, usize, i8)>> = HashMap::new();
            for a_idx in 0..m_cols {
                for b_idx in (a_idx + 1)..m_cols {
                    let pa = fb.points[a_idx];
                    let pb = fb.points[b_idx];
                    for &(sa, sb) in &[(1i8, 1i8), (1, -1), (-1, 1), (-1, -1)] {
                        let p1 = if sa == 1 { pa } else { curve.neg(pa) };
                        let p2 = if sb == 1 { pb } else { curve.neg(pb) };
                        let s = curve.add_raw(p1, p2);
                        let entry = pair_map.entry(s).or_default();
                        if entry.len() < 2 {
                            entry.push((a_idx, sa, b_idx, sb));
                        }
                    }
                }
            }

            let mut guard = 0usize;
            while rows.len() < target_rows && guard < target_rows * 400 {
                guard += 1;
                if deg == 1 {
                    let c0 = rng_p3c.gen_range(m_cols as u64) as usize;
                    let s0 = if rng_p3c.next_u64() & 1 == 0 { 1i8 } else { -1i8 };
                    let p0 = if s0 == 1 {
                        fb.points[c0]
                    } else {
                        curve.neg(fb.points[c0])
                    };
                    let need = curve.neg(p0);
                    if let Some(pairs) = pair_map.get(&need) {
                        let &(ca, sa, cb, sb) = &pairs[rng_p3c.gen_range(pairs.len() as u64) as usize];
                        if ca != c0 && cb != c0 {
                            let pa = if sa == 1 { fb.points[ca] } else { curve.neg(fb.points[ca]) };
                            let pb = if sb == 1 { fb.points[cb] } else { curve.neg(fb.points[cb]) };
                            let p_res = interp_d1_line(&curve, pa, pb, &mut dummy_ops);
                            debug_assert_eq!(p_res, p0);
                            let row = make_sparse_row(&[(ca, sa), (cb, sb), (c0, s0)], curve.order);
                            if seen.insert(row.clone()) {
                                nnz_total += row.len();
                                rows.push(row);
                            }
                        }
                    }
                } else {
                    let (pts, mut entries) =
                        fb.sample_distinct_x_points(&curve, k_in - 1, None, &mut rng_p3c);
                    let sum_prefix = curve.sum_points_raw(&pts);
                    let need = curve.neg(sum_prefix);
                    if let Some(pairs) = pair_map.get(&need) {
                        let &(ca, sa, cb, sb) = &pairs[rng_p3c.gen_range(pairs.len() as u64) as usize];
                        if !entries.iter().any(|&(c, _)| c == ca || c == cb) {
                            let pa = if sa == 1 { fb.points[ca] } else { curve.neg(fb.points[ca]) };
                            let pb = if sb == 1 { fb.points[cb] } else { curve.neg(fb.points[cb]) };
                            // Verify exact geometric plane-curve interpolation on the first 3d-1 points yields pb!
                            let mut all_in = pts;
                            all_in.push(pa);
                            let p_res = if deg == 2 {
                                let arr: [Point; 5] = [all_in[0], all_in[1], all_in[2], all_in[3], all_in[4]];
                                interp_d2_conic(&curve, &arr, &mut dummy_ops).0
                            } else {
                                let arr: [Point; 8] = [
                                    all_in[0], all_in[1], all_in[2], all_in[3], all_in[4], all_in[5],
                                    all_in[6], all_in[7],
                                ];
                                interp_d3_cubic(&curve, &arr, &mut dummy_ops).0
                            };
                            debug_assert_eq!(p_res, pb);
                            entries.push((ca, sa));
                            entries.push((cb, sb));
                            let row = make_sparse_row(&entries, curve.order);
                            if seen.insert(row.clone()) {
                                nnz_total += row.len();
                                rows.push(row);
                            }
                        }
                    }
                }
            }
            let core = prune_two_core(m_cols, &rows);
            let mean_w = if rows.is_empty() {
                0.0
            } else {
                nnz_total as f64 / rows.len() as f64
            };
            p3c_mean_weight_sum[di] += mean_w;
            p3c_col_surv_sum[di] += core.col_survival_frac;
            p3c_row_surv_sum[di] += core.row_survival_frac;
        }
        p3c_count += 1;
    }

    // =========================================================================
    // PANEL 4: End-to-End Live Benchmarks (28 Cold Prime-Order Curves 12b..18b)
    // =========================================================================
    let mut rng_p4_targets = SplitMix64::new(cfg.panel4_targets);
    let mut rng_p4_rho = SplitMix64::new(cfg.panel4_rho_seeds);
    let mut rng_p4_ic = SplitMix64::new(cfg.panel4_ic_harvest);

    let mut log2_n = Vec::with_capacity(curves_28.len());
    let mut log2_rho_ops = Vec::with_capacity(curves_28.len());
    let mut log2_rho_fmul = Vec::with_capacity(curves_28.len());
    let mut log2_rho_ms = Vec::with_capacity(curves_28.len());
    let mut log2_d1_ops = Vec::with_capacity(curves_28.len());
    let mut log2_d1_fmul = Vec::with_capacity(curves_28.len());
    let mut log2_d1_ms = Vec::with_capacity(curves_28.len());
    let mut log2_d2_ops = Vec::with_capacity(curves_28.len());
    let mut log2_d2_fmul = Vec::with_capacity(curves_28.len());
    let mut log2_d2_ms = Vec::with_capacity(curves_28.len());
    let mut log2_d3_ops = Vec::with_capacity(curves_28.len());
    let mut log2_d3_fmul = Vec::with_capacity(curves_28.len());
    let mut log2_d3_ms = Vec::with_capacity(curves_28.len());

    let mut rho_verified_total = 0usize;
    let mut rho_solves_total = 0usize;
    let mut d1_verified = 0usize;
    let mut d2_verified = 0usize;
    let mut d3_verified = 0usize;
    let mut rho_wins_all = 0usize;
    let mut strict_ordering_count = 0usize;
    let mut max_rho_peak_bytes = 0usize;
    let mut p4_rows_json = Vec::new();

    for (idx, &(curve, g)) in curves_28.iter().enumerate() {
        let k_secret = 2 + rng_p4_targets.gen_range(curve.order - 3);
        let q = curve.scalar_mul_raw(g, k_secret);

        // 1. pollard_rho_w16_neg (4 seeds per curve = 112 total verified solves)
        let mut rho_ops_sum = 0u64;
        let mut rho_fmul_sum = 0u64;
        let mut rho_ms_sum = 0.0f64;
        for _ in 0..cfg.rho_seeds_per_curve {
            let t0 = Instant::now();
            let res = solve_ecdlp_pollard_rho_w16_neg(&curve, g, q, &mut rng_p4_rho);
            let dt = t0.elapsed().as_secs_f64() * 1000.0;
            rho_solves_total += 1;
            if res.verified && res.k_rec == k_secret {
                rho_verified_total += 1;
            }
            rho_ops_sum += res.ops.ops30();
            rho_fmul_sum += res.ops.fmul;
            rho_ms_sum += dt;
            max_rho_peak_bytes = max_rho_peak_bytes.max(res.peak_bytes);
        }
        let rho_mean_ops = rho_ops_sum as f64 / cfg.rho_seeds_per_curve as f64;
        let rho_mean_fmul = rho_fmul_sum as f64 / cfg.rho_seeds_per_curve as f64;
        let rho_mean_ms = (rho_ms_sum / cfg.rho_seeds_per_curve as f64).max(1e-4);

        // 2. line_d1_ic (M_fb = ceil(1.25 * sqrt(N)))
        let fb_d1 = ((curve.order as f64).sqrt() * cfg.d1_fb_sqrt_mult).ceil() as usize;
        let t0 = Instant::now();
        let r1 = solve_ecdlp_plane_curve_ic(&curve, g, q, 1, fb_d1, &mut rng_p4_ic);
        let d1_ms = (t0.elapsed().as_secs_f64() * 1000.0).max(1e-4);
        if r1.verified && r1.k_rec == k_secret {
            d1_verified += 1;
        }

        // 3. conic_d2_ic (compact optimal M_fb = max(36, ceil(2.0 * N^(1/3))))
        let fb_d23 = (((curve.order as f64).cbrt() * cfg.d2_d3_fb_cbrt_mult).ceil() as usize)
            .max(cfg.d2_d3_min_fb_x);
        let t0 = Instant::now();
        let r2 = solve_ecdlp_plane_curve_ic(&curve, g, q, 2, fb_d23, &mut rng_p4_ic);
        let d2_ms = (t0.elapsed().as_secs_f64() * 1000.0).max(1e-4);
        if r2.verified && r2.k_rec == k_secret {
            d2_verified += 1;
        }

        // 4. cubic_d3_cayley_bacharach_ic (compact optimal M_fb = max(36, ceil(2.0 * N^(1/3))))
        let t0 = Instant::now();
        let r3 = solve_ecdlp_plane_curve_ic(&curve, g, q, 3, fb_d23, &mut rng_p4_ic);
        let d3_ms = (t0.elapsed().as_secs_f64() * 1000.0).max(1e-4);
        if r3.verified && r3.k_rec == k_secret {
            d3_verified += 1;
        }

        let d1_ops = r1.total_ops.ops30() as f64;
        let d2_ops = r2.total_ops.ops30() as f64;
        let d3_ops = r3.total_ops.ops30() as f64;
        if rho_mean_ops < d1_ops && rho_mean_ops < d2_ops && rho_mean_ops < d3_ops {
            rho_wins_all += 1;
        }
        if rho_mean_ops < d1_ops && d1_ops < d2_ops && d2_ops < d3_ops {
            strict_ordering_count += 1;
        }

        log2_n.push((curve.order as f64).log2());
        log2_rho_ops.push(rho_mean_ops.log2());
        log2_rho_fmul.push(rho_mean_fmul.max(1.0).log2());
        log2_rho_ms.push(rho_mean_ms.log2());
        log2_d1_ops.push(d1_ops.log2());
        log2_d1_fmul.push((r1.total_ops.fmul as f64).max(1.0).log2());
        log2_d1_ms.push(d1_ms.log2());
        log2_d2_ops.push(d2_ops.log2());
        log2_d2_fmul.push((r2.total_ops.fmul as f64).max(1.0).log2());
        log2_d2_ms.push(d2_ms.log2());
        log2_d3_ops.push(d3_ops.log2());
        log2_d3_fmul.push((r3.total_ops.fmul as f64).max(1.0).log2());
        log2_d3_ms.push(d3_ms.log2());

        p4_rows_json.push(format!(
            "{{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"rho_ops30\": {:.2}, \"rho_fmul\": {:.2}, \"rho_ms\": {:.4}, \"d1_ops30\": {}, \"d1_harvest_ops30\": {}, \"d1_la_ops30\": {}, \"d1_trials\": {}, \"d1_ms\": {:.4}, \"d1_fb_cols\": {}, \"d2_ops30\": {}, \"d2_harvest_ops30\": {}, \"d2_la_ops30\": {}, \"d2_trials\": {}, \"d2_ms\": {:.4}, \"d2_fb_cols\": {}, \"d3_ops30\": {}, \"d3_harvest_ops30\": {}, \"d3_la_ops30\": {}, \"d3_trials\": {}, \"d3_ms\": {:.4}, \"d3_fb_cols\": {}}}",
            idx,
            curve.bits,
            curve.p,
            curve.order,
            rho_mean_ops,
            rho_mean_fmul,
            rho_mean_ms,
            r1.total_ops.ops30(),
            r1.harvest_ops.ops30(),
            r1.la_ops.ops30(),
            r1.trials,
            d1_ms,
            r1.fb_cols,
            r2.total_ops.ops30(),
            r2.harvest_ops.ops30(),
            r2.la_ops.ops30(),
            r2.trials,
            d2_ms,
            r2.fb_cols,
            r3.total_ops.ops30(),
            r3.harvest_ops.ops30(),
            r3.la_ops.ops30(),
            r3.trials,
            d3_ms,
            r3.fb_cols,
        ));
    }

    let mut rng_boot = SplitMix64::new(cfg.panel4_bootstrap);
    let nb = cfg.bootstrap_resamples;
    let ols_rho_ops = fit_ols_bootstrap(&log2_n, &log2_rho_ops, nb, &mut rng_boot);
    let ols_d1_ops = fit_ols_bootstrap(&log2_n, &log2_d1_ops, nb, &mut rng_boot);
    let ols_d2_ops = fit_ols_bootstrap(&log2_n, &log2_d2_ops, nb, &mut rng_boot);
    let ols_d3_ops = fit_ols_bootstrap(&log2_n, &log2_d3_ops, nb, &mut rng_boot);

    let ols_rho_fmul = fit_ols_bootstrap(&log2_n, &log2_rho_fmul, nb, &mut rng_boot);
    let ols_d1_fmul = fit_ols_bootstrap(&log2_n, &log2_d1_fmul, nb, &mut rng_boot);
    let ols_d2_fmul = fit_ols_bootstrap(&log2_n, &log2_d2_fmul, nb, &mut rng_boot);
    let ols_d3_fmul = fit_ols_bootstrap(&log2_n, &log2_d3_fmul, nb, &mut rng_boot);

    let ols_rho_ms = fit_ols_bootstrap(&log2_n, &log2_rho_ms, nb, &mut rng_boot);
    let ols_d1_ms = fit_ols_bootstrap(&log2_n, &log2_d1_ms, nb, &mut rng_boot);
    let ols_d2_ms = fit_ols_bootstrap(&log2_n, &log2_d2_ms, nb, &mut rng_boot);
    let ols_d3_ms = fit_ols_bootstrap(&log2_n, &log2_d3_ms, nb, &mut rng_boot);

    let wall_s = t_total.elapsed().as_secs_f64();

    // Compute Panel 3A & 3B summary stats
    let mut p3a_deg_json = Vec::new();
    let mut p3a_max_abs_z = 0.0f64;
    for di in 0..3 {
        let obs = p3a_hits[di] as f64;
        let thy_p = p3a_exp_hits_p[di];
        let thy_n = p3a_exp_hits_n[di];
        let ratio_p = obs / thy_p;
        let ratio_n = obs / thy_n;
        let z = (obs - thy_n) / p3a_var_n[di].sqrt();
        p3a_max_abs_z = p3a_max_abs_z.max(z.abs());
        let ops_per_trial = p3a_ops[di].ops30() as f64 / p3a_trials[di] as f64;
        let fmul_per_trial = p3a_ops[di].fmul as f64 / p3a_trials[di] as f64;
        p3a_deg_json.push(format!(
            "{{\"degree\": {}, \"trials\": {}, \"hits\": {}, \"expected_hits_p\": {:.3}, \"expected_hits_n\": {:.3}, \"obs_over_thy_p\": {:.5}, \"obs_over_thy_n\": {:.5}, \"z_score\": {:.4}, \"ops30_per_trial\": {:.2}, \"fmul_per_trial\": {:.2}}}",
            di + 1,
            p3a_trials[di],
            p3a_hits[di],
            thy_p,
            thy_n,
            ratio_p,
            ratio_n,
            z,
            ops_per_trial,
            fmul_per_trial
        ));
    }

    let mut p3b_deg_json = Vec::new();
    for (di, deg) in [2usize, 3usize].iter().enumerate() {
        let obs = p3b_hits[di] as f64;
        let thy = p3b_exp_hits_p[di];
        let ratio = obs / thy;
        let z = (obs - thy) / p3b_var_p[di].sqrt();
        p3b_deg_json.push(format!(
            "{{\"degree\": {}, \"trials\": {}, \"splits\": {}, \"hits\": {}, \"expected_hits\": {:.3}, \"obs_over_thy\": {:.5}, \"z_score\": {:.4}, \"alg_checked\": {}, \"sum_ok\": {}, \"s3_ok\": {}, \"ops30_per_trial\": {:.2}}}",
            deg,
            p3b_trials[di],
            p3b_splits[di],
            p3b_hits[di],
            thy,
            ratio,
            z,
            p3b_alg_checked[di],
            p3b_sum_ok[di],
            p3b_s3_ok[di],
            p3b_ops[di].ops30() as f64 / p3b_trials[di] as f64
        ));
    }

    let mut p3c_deg_json = Vec::new();
    for di in 0..3 {
        p3c_deg_json.push(format!(
            "{{\"degree\": {}, \"theoretical_row_weight\": {}, \"mean_row_weight\": {:.4}, \"mean_col_survival\": {:.5}, \"mean_row_survival\": {:.5}}}",
            di + 1,
            3 * (di + 1),
            p3c_mean_weight_sum[di] / p3c_count as f64,
            p3c_col_surv_sum[di] / p3c_count as f64,
            p3c_row_surv_sum[di] / p3c_count as f64
        ));
    }

    // 18b means for executive summary
    let mut b18_rho = 0.0;
    let mut b18_d1 = 0.0;
    let mut b18_d2 = 0.0;
    let mut b18_d3 = 0.0;
    let mut b18_cnt = 0.0;
    for (i, &(c, _)) in curves_28.iter().enumerate() {
        if c.bits == 18 {
            b18_rho += 2.0f64.powf(log2_rho_ops[i]);
            b18_d1 += 2.0f64.powf(log2_d1_ops[i]);
            b18_d2 += 2.0f64.powf(log2_d2_ops[i]);
            b18_d3 += 2.0f64.powf(log2_d3_ops[i]);
            b18_cnt += 1.0;
        }
    }
    b18_rho /= b18_cnt;
    b18_d1 /= b18_cnt;
    b18_d2 /= b18_cnt;
    b18_d3 /= b18_cnt;

    let out_json = format!(
        "{{\n\
  \"study_id\": \"PRIME-CAYLEY-BACHARACH-PLANE-CURVE-INTERPOLATION-20261225\",\n\
  \"expspec_id\": \"EXP-PPCB-001\",\n\
  \"wall_s\": {:.4},\n\
  \"panel1_summary\": {{\n\
    \"curves\": {},\n\
    \"d1_total\": {}, \"d1_pass\": {}, \"d1_ops30_per_interp\": {:.2},\n\
    \"d2_total\": {}, \"d2_pass\": {}, \"d2_ops30_per_interp\": {:.2},\n\
    \"d3_total\": {}, \"d3_pass\": {}, \"d3_ops30_per_interp\": {:.2},\n\
    \"cb_uniqueness_total\": {}, \"cb_uniqueness_pass\": {}\n\
  }},\n\
  \"panel2_summary\": {{\n\
    \"curves\": {}, \"d1_verified\": {}, \"d2_verified\": {}, \"d3_verified\": {}, \"total_verified\": {}\n\
  }},\n\
  \"panel2_rows\": [\n    {}\n  ],\n\
  \"panel3a_summary\": {{\n\
    \"total_trials\": {},\n\
    \"max_abs_z\": {:.4},\n\
    \"degrees\": [\n      {}\n    ]\n\
  }},\n\
  \"panel3b_summary\": {{\n\
    \"total_trials\": {},\n\
    \"total_alg_checked\": {},\n\
    \"total_sum_ok\": {},\n\
    \"total_s3_ok\": {},\n\
    \"degrees\": [\n      {}\n    ]\n\
  }},\n\
  \"panel3c_summary\": {{\n\
    \"curves\": {},\n\
    \"matched_cols\": {},\n\
    \"row_ratio\": {:.2},\n\
    \"degrees\": [\n      {}\n    ]\n\
  }},\n\
  \"panel4_summary\": {{\n\
    \"curves\": {},\n\
    \"rho_solves\": {}, \"rho_verified\": {},\n\
    \"d1_verified\": {}, \"d2_verified\": {}, \"d3_verified\": {},\n\
    \"rho_wins_all\": {},\n\
    \"strict_ordering_rho_lt_d1_lt_d2_lt_d3\": {},\n\
    \"max_rho_peak_bytes\": {},\n\
    \"bits18_mean_ops30\": {{\"rho\": {:.2}, \"d1\": {:.2}, \"d2\": {:.2}, \"d3\": {:.2}, \"d1_over_rho\": {:.2}, \"d2_over_rho\": {:.2}, \"d3_over_rho\": {:.2}}},\n\
    \"ols_ops30\": {{\n\
      \"pollard_rho_w16_neg\": {},\n\
      \"line_d1_ic\": {},\n\
      \"conic_d2_ic\": {},\n\
      \"cubic_d3_cayley_bacharach_ic\": {}\n\
    }},\n\
    \"ols_fmul\": {{\n\
      \"pollard_rho_w16_neg\": {},\n\
      \"line_d1_ic\": {},\n\
      \"conic_d2_ic\": {},\n\
      \"cubic_d3_cayley_bacharach_ic\": {}\n\
    }},\n\
    \"ols_wall_ms\": {{\n\
      \"pollard_rho_w16_neg\": {},\n\
      \"line_d1_ic\": {},\n\
      \"conic_d2_ic\": {},\n\
      \"cubic_d3_cayley_bacharach_ic\": {}\n\
    }}\n\
  }},\n\
  \"panel4_rows\": [\n    {}\n  ]\n\
}}\n",
        wall_s,
        curves_28.len(),
        p1_d1_total,
        p1_d1_pass,
        p1_d1_ops.ops30() as f64 / p1_d1_total as f64,
        p1_d2_total,
        p1_d2_pass,
        p1_d2_ops.ops30() as f64 / p1_d2_total as f64,
        p1_d3_total,
        p1_d3_pass,
        p1_d3_ops.ops30() as f64 / p1_d3_total as f64,
        p1_cb_total,
        p1_cb_pass,
        cfg.panel2_small_bits.len(),
        p2_d1_ver,
        p2_d2_ver,
        p2_d3_ver,
        p2_d1_ver + p2_d2_ver + p2_d3_ver,
        p2_rows_json.join(",\n    "),
        p3a_trials[0] + p3a_trials[1] + p3a_trials[2],
        p3a_max_abs_z,
        p3a_deg_json.join(",\n      "),
        p3b_trials[0] + p3b_trials[1],
        p3b_alg_checked[0] + p3b_alg_checked[1],
        p3b_sum_ok[0] + p3b_sum_ok[1],
        p3b_s3_ok[0] + p3b_s3_ok[1],
        p3b_deg_json.join(",\n      "),
        p3c_count,
        cfg.p3c_matched_cols,
        cfg.p3c_row_ratio,
        p3c_deg_json.join(",\n      "),
        curves_28.len(),
        rho_solves_total,
        rho_verified_total,
        d1_verified,
        d2_verified,
        d3_verified,
        rho_wins_all,
        strict_ordering_count,
        max_rho_peak_bytes,
        b18_rho,
        b18_d1,
        b18_d2,
        b18_d3,
        b18_d1 / b18_rho,
        b18_d2 / b18_rho,
        b18_d3 / b18_rho,
        fmt_ols_json(&ols_rho_ops),
        fmt_ols_json(&ols_d1_ops),
        fmt_ols_json(&ols_d2_ops),
        fmt_ols_json(&ols_d3_ops),
        fmt_ols_json(&ols_rho_fmul),
        fmt_ols_json(&ols_d1_fmul),
        fmt_ols_json(&ols_d2_fmul),
        fmt_ols_json(&ols_d3_fmul),
        fmt_ols_json(&ols_rho_ms),
        fmt_ols_json(&ols_d1_ms),
        fmt_ols_json(&ols_d2_ms),
        fmt_ols_json(&ols_d3_ms),
        p4_rows_json.join(",\n    ")
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, out_json).expect("write results.json");

    println!(
        "Wave 87B complete in {:.3}s | P1: d1={}/{} d2={}/{} d3={}/{} CB={}/{} | P2: {}/36 | P3A max|Z|={:.3} | P3B S3={}/{} | P4: rho={}/{} d1={}/28 d2={}/28 d3={}/28 ordering={}/28 | OLS ops30: rho={:.4} d1={:.4} d2={:.4} d3={:.4}",
        wall_s,
        p1_d1_pass, p1_d1_total,
        p1_d2_pass, p1_d2_total,
        p1_d3_pass, p1_d3_total,
        p1_cb_pass, p1_cb_total,
        p2_d1_ver + p2_d2_ver + p2_d3_ver,
        p3a_max_abs_z,
        p3b_s3_ok[0] + p3b_s3_ok[1], p3b_alg_checked[0] + p3b_alg_checked[1],
        rho_verified_total, rho_solves_total,
        d1_verified, d2_verified, d3_verified,
        strict_ordering_count,
        ols_rho_ops.slope, ols_d1_ops.slope, ols_d2_ops.slope, ols_d3_ops.slope
    );
}
