#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_mw_cdh_dlp::{
    binary_mi_bc, cdh_via_sqdh, distortion_tate_pairing, dot, find_primitive_root,
    find_smooth_aux_curve, fit_ridge_linear, is_smooth, isqrt_u64, largest_prime_factor,
    legendre_symbol, mod_add, mod_mul, mod_sub, multiplicative_order_mod, ols_log2, roc_auc,
    sample_prime_order_curve, sample_supersingular_k2_curve, solve_den_boer, solve_maurer_wolf,
    solve_pollard_rho_w16, CdhOracle, ColdCoordCdhPredictor, EcPoint, OlsFit, SplitMix64,
    SqdhOracle,
};

struct SeedsConfig {
    p1_curve_seed: u64,
    p1_aux_seed: u64,
    p1_target_seed: u64,
    p1_rho_seed: u64,
    p2_curve_seed: u64,
    p2_target_seed: u64,
    p2_sqdh_seed: u64,
    p3_cold_curve_seed: u64,
    p3_cold_triples_seed: u64,
    p3_ddh_seed: u64,
    p3_k2_curve_seed: u64,
    p3_k2_ddh_seed: u64,
    p4_rho_targets_seed: u64,
    p4_rho_walks_seed: u64,
    p1_bits: Vec<u32>,
    p2_bits: Vec<u32>,
    p3_cold_bits: Vec<u32>,
    p3_k2_bits: Vec<u32>,
    aux_smooth_bound: u64,
    nm1_smooth_bound: u64,
    sqdh_triples_per_curve: usize,
    triples_per_cold_curve: usize,
    train_triples_per_cold_curve: usize,
    ddh_tuples_per_cold_curve: usize,
    ddh_tuples_per_k2_curve: usize,
    affine_coeff_bound: i64,
    small_affine_coeff_bound: i64,
    min_cold_embedding_degree: u64,
    rho_targets_per_cold_curve: usize,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').unwrap();
    let num_str: String = rest[colon + 1..]
        .chars()
        .skip_while(|c| c.is_whitespace())
        .take_while(|c| c.is_ascii_digit())
        .collect();
    num_str.parse::<u64>().unwrap()
}

fn extract_u32_vec(text: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = text.find(&needle).unwrap_or_else(|| panic!("missing array {key}"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').unwrap();
    let rb = rest.find(']').unwrap();
    rest[lb + 1..rb]
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().unwrap())
            }
        })
        .collect()
}

fn parse_seeds(path: &str) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsConfig {
        p1_curve_seed: extract_u64(&text, "panel1_curve_gen"),
        p1_aux_seed: extract_u64(&text, "panel1_aux_curve_gen"),
        p1_target_seed: extract_u64(&text, "panel1_target_q"),
        p1_rho_seed: extract_u64(&text, "panel1_rho_walks"),
        p2_curve_seed: extract_u64(&text, "panel2_curve_gen"),
        p2_target_seed: extract_u64(&text, "panel2_target_q"),
        p2_sqdh_seed: extract_u64(&text, "panel2_sqdh_triples"),
        p3_cold_curve_seed: extract_u64(&text, "panel3_cold_curve_gen"),
        p3_cold_triples_seed: extract_u64(&text, "panel3_cold_triples"),
        p3_ddh_seed: extract_u64(&text, "panel3_ddh_tuples"),
        p3_k2_curve_seed: extract_u64(&text, "panel3_k2_curve_gen"),
        p3_k2_ddh_seed: extract_u64(&text, "panel3_k2_ddh_tuples"),
        p4_rho_targets_seed: extract_u64(&text, "panel4_rho_targets"),
        p4_rho_walks_seed: extract_u64(&text, "panel4_rho_walks"),
        p1_bits: extract_u32_vec(&text, "panel1_curve_bits"),
        p2_bits: extract_u32_vec(&text, "panel2_curve_bits"),
        p3_cold_bits: extract_u32_vec(&text, "panel3_cold_curve_bits"),
        p3_k2_bits: extract_u32_vec(&text, "panel3_k2_curve_bits"),
        aux_smooth_bound: extract_u64(&text, "aux_smoothness_bound"),
        nm1_smooth_bound: extract_u64(&text, "nm1_smoothness_bound"),
        sqdh_triples_per_curve: extract_u64(&text, "sqdh_triples_per_curve") as usize,
        triples_per_cold_curve: extract_u64(&text, "triples_per_cold_curve") as usize,
        train_triples_per_cold_curve: extract_u64(&text, "train_triples_per_cold_curve") as usize,
        ddh_tuples_per_cold_curve: extract_u64(&text, "ddh_tuples_per_cold_curve") as usize,
        ddh_tuples_per_k2_curve: extract_u64(&text, "ddh_tuples_per_k2_curve") as usize,
        affine_coeff_bound: extract_u64(&text, "affine_coeff_bound") as i64,
        small_affine_coeff_bound: extract_u64(&text, "small_affine_coeff_bound") as i64,
        min_cold_embedding_degree: extract_u64(&text, "min_cold_embedding_degree"),
        rho_targets_per_cold_curve: extract_u64(&text, "rho_targets_per_cold_curve") as usize,
    }
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6},\"r2\":{:.6},\"n\":{}}}",
        o.slope, o.intercept, o.ci_low, o.ci_high, o.r2, o.n
    )
}

fn extract_cdh_features(p: u64, a_pt: EcPoint, b_pt: EcPoint) -> Vec<f64> {
    let pf = p as f64;
    let (xa, ya) = match a_pt {
        EcPoint::Affine(x, y) => (x, y),
        EcPoint::Inf => (0, 0),
    };
    let (xb, yb) = match b_pt {
        EcPoint::Affine(x, y) => (x, y),
        EcPoint::Inf => (0, 0),
    };
    vec![
        1.0,
        xa as f64 / pf,
        ya as f64 / pf,
        xb as f64 / pf,
        yb as f64 / pf,
        mod_mul(xa, xb, p) as f64 / pf,
        mod_add(xa, xb, p) as f64 / pf,
        ((xa ^ xb) & 1) as f64,
    ]
}

fn extract_ddh_features(p: u64, g_pt: EcPoint, a_pt: EcPoint, b_pt: EcPoint, t_pt: EcPoint) -> Vec<f64> {
    let pf = p as f64;
    let (xg, _) = match g_pt {
        EcPoint::Affine(x, y) => (x, y),
        EcPoint::Inf => (0, 0),
    };
    let (xa, ya) = match a_pt {
        EcPoint::Affine(x, y) => (x, y),
        EcPoint::Inf => (0, 0),
    };
    let (xb, yb) = match b_pt {
        EcPoint::Affine(x, y) => (x, y),
        EcPoint::Inf => (0, 0),
    };
    let (xt, yt) = match t_pt {
        EcPoint::Affine(x, y) => (x, y),
        EcPoint::Inf => (0, 0),
    };
    let xab = mod_mul(xa, xb, p);
    let xgt = mod_mul(xg, xt, p);
    let cross = mod_sub(xab, xgt, p);
    vec![
        1.0,
        xa as f64 / pf,
        ya as f64 / pf,
        xb as f64 / pf,
        yb as f64 / pf,
        xt as f64 / pf,
        yt as f64 / pf,
        cross as f64 / pf,
        (xab as f64 / pf) * (xgt as f64 / pf),
    ]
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
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let t_total = Instant::now();
    let cfg = parse_seeds(&seeds_path);

    // ========================================================================
    // PANEL 1: Live Maurer-Wolf E_{aux}(F_N) CDH -> DLP Positive Control A
    // ========================================================================
    let mut p1_rng_c = SplitMix64::new(cfg.p1_curve_seed);
    let mut p1_rng_a = SplitMix64::new(cfg.p1_aux_seed);
    let mut p1_rng_q = SplitMix64::new(cfg.p1_target_seed);
    let mut p1_rng_r = SplitMix64::new(cfg.p1_rho_seed);

    let mut p1_rows_json = Vec::new();
    let mut p1_ns = Vec::new();
    let mut p1_mw_queries = Vec::new();
    let mut p1_mw_total_ops = Vec::new();
    let mut p1_rho_steps = Vec::new();
    let mut p1_rho_ops30 = Vec::new();
    let mut p1_verified = 0usize;
    let mut p1_rho_verified = 0usize;
    let mut p1_nonsmooth_both = 0usize;
    let mut p1_beats_rho_18_20_ops = 0usize;
    let mut p1_beats_rho_18_20_steps = 0usize;
    let mut p1_18_20_count = 0usize;
    let mut p1_max_aux_lpf = 0u64;

    for (idx, &bits) in cfg.p1_bits.iter().enumerate() {
        let curve = sample_prime_order_curve(bits, &mut p1_rng_c, |_, n| {
            let s = isqrt_u64(n);
            largest_prime_factor(n - 1) > s && largest_prime_factor(n + 1) > s
        });
        let lpf_nm1 = largest_prime_factor(curve.n - 1);
        let lpf_np1 = largest_prime_factor(curve.n + 1);
        if lpf_nm1 > isqrt_u64(curve.n) && lpf_np1 > isqrt_u64(curve.n) {
            p1_nonsmooth_both += 1;
        }
        let aux = find_smooth_aux_curve(curve.n, cfg.aux_smooth_bound, &mut p1_rng_a);
        let aux_lpf = largest_prime_factor(aux.n);
        if aux_lpf > p1_max_aux_lpf {
            p1_max_aux_lpf = aux_lpf;
        }

        let k_secret = p1_rng_q.gen_range(2, curve.n - 1);
        let q = curve.mul(curve.g, k_secret);

        let mut oracle = CdhOracle::new(curve);
        let mw = solve_maurer_wolf(&curve, &aux, q, &mut oracle, 64);
        assert!(mw.solved && mw.k_rec == k_secret, "Panel 1 Maurer-Wolf failed on curve {idx}");
        p1_verified += 1;

        let rho_seed = p1_rng_r.next_u64();
        let rho = solve_pollard_rho_w16(&curve, q, rho_seed);
        assert!(rho.solved && rho.k_rec == k_secret, "Panel 1 rho failed on curve {idx}");
        p1_rho_verified += 1;

        let mw_total = mw.cdh_queries + mw.group_ops;
        p1_ns.push(curve.n as f64);
        p1_mw_queries.push(mw.cdh_queries as f64);
        p1_mw_total_ops.push(mw_total as f64);
        p1_rho_steps.push(rho.steps as f64);
        p1_rho_ops30.push(rho.ops30 as f64);

        if bits >= 18 {
            p1_18_20_count += 1;
            if mw.cdh_queries < rho.steps {
                p1_beats_rho_18_20_steps += 1;
            }
            if mw_total < rho.ops30 {
                p1_beats_rho_18_20_ops += 1;
            }
        }

        p1_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"lpf_nm1\":{},\"lpf_np1\":{},\"aux_a\":{},\"aux_b\":{},\"aux_order\":{},\"aux_lpf\":{},\"shift_d\":{},\"mw_cdh_queries\":{},\"mw_group_ops\":{},\"mw_total_ops\":{},\"mw_wall_ms\":{:.4},\"rho_steps\":{},\"rho_ops30\":{},\"rho_wall_ms\":{:.4},\"verified\":true}}",
            idx, bits, curve.p, curve.n, lpf_nm1, lpf_np1, aux.a, aux.b, aux.n, aux_lpf,
            mw.shift_d, mw.cdh_queries, mw.group_ops, mw_total, mw.wall_ms,
            rho.steps, rho.ops30, rho.wall_ms
        ));
    }

    let p1_mw_q_ols = ols_log2(&p1_ns, &p1_mw_queries);
    let p1_mw_tot_ols = ols_log2(&p1_ns, &p1_mw_total_ops);
    let p1_rho_steps_ols = ols_log2(&p1_ns, &p1_rho_steps);
    let p1_rho_ops30_ols = ols_log2(&p1_ns, &p1_rho_ops30);

    // ========================================================================
    // PANEL 2: Live Den Boer Smooth-(N-1) Control + SQDH <-> CDH Polarization
    // ========================================================================
    let mut p2_rng_c = SplitMix64::new(cfg.p2_curve_seed);
    let mut p2_rng_q = SplitMix64::new(cfg.p2_target_seed);
    let mut p2_rng_s = SplitMix64::new(cfg.p2_sqdh_seed);

    let mut p2_rows_json = Vec::new();
    let mut p2_ns = Vec::new();
    let mut p2_db_queries = Vec::new();
    let mut p2_verified = 0usize;
    let mut p2_sqdh_total = 0usize;
    let mut p2_sqdh_verified = 0usize;

    for (idx, &bits) in cfg.p2_bits.iter().enumerate() {
        let curve = sample_prime_order_curve(bits, &mut p2_rng_c, |_, n| {
            is_smooth(n - 1, cfg.nm1_smooth_bound)
        });
        let prim_root = find_primitive_root(curve.n);
        let lpf_nm1 = largest_prime_factor(curve.n - 1);
        let k_secret = p2_rng_q.gen_range(2, curve.n - 1);
        let q = curve.mul(curve.g, k_secret);

        let mut oracle = CdhOracle::new(curve);
        let db = solve_den_boer(&curve, prim_root, q, &mut oracle);
        assert!(db.solved && db.k_rec == k_secret, "Panel 2 Den Boer failed on curve {idx}");
        p2_verified += 1;

        let mut curve_sqdh_ok = 0usize;
        {
            let mut sqdh = SqdhOracle::new(&mut oracle);
            for _ in 0..cfg.sqdh_triples_per_curve {
                let a = p2_rng_s.gen_range(1, curve.n);
                let b = p2_rng_s.gen_range(1, curve.n);
                let pa = curve.mul(curve.g, a);
                let pb = curve.mul(curve.g, b);
                let got = cdh_via_sqdh(&curve, &mut sqdh, pa, pb);
                let exp = curve.mul(curve.g, mod_mul(a, b, curve.n));
                p2_sqdh_total += 1;
                if got == exp {
                    p2_sqdh_verified += 1;
                    curve_sqdh_ok += 1;
                }
            }
        }
        assert_eq!(curve_sqdh_ok, cfg.sqdh_triples_per_curve);

        p2_ns.push(curve.n as f64);
        p2_db_queries.push(db.cdh_queries as f64);

        p2_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"lpf_nm1\":{},\"prim_root\":{},\"db_cdh_queries\":{},\"db_group_ops\":{},\"db_wall_ms\":{:.4},\"sqdh_verified\":{},\"sqdh_total\":{},\"verified\":true}}",
            idx, bits, curve.p, curve.n, lpf_nm1, prim_root,
            db.cdh_queries, db.group_ops, db.wall_ms, curve_sqdh_ok, cfg.sqdh_triples_per_curve
        ));
    }

    let p2_db_ols = ols_log2(&p2_ns, &p2_db_queries);

    // ========================================================================
    // PANEL 3B POSITIVE CONTROL: 16 Supersingular k=2 Distortion Tate Pairing
    // ========================================================================
    let mut p3_k2_rng_c = SplitMix64::new(cfg.p3_k2_curve_seed);
    let mut p3_k2_rng_t = SplitMix64::new(cfg.p3_k2_ddh_seed);

    let mut p3_k2_rows_json = Vec::new();
    let mut p3_k2_scores = Vec::new();
    let mut p3_k2_preds = Vec::new();
    let mut p3_k2_labels = Vec::new();
    let mut p3_k2_curves_broken = 0usize;
    let mut p3_k2_correct_total = 0usize;
    let mut p3_k2_tuples_total = 0usize;

    for (idx, &bits) in cfg.p3_k2_bits.iter().enumerate() {
        let ss = sample_supersingular_k2_curve(bits, &mut p3_k2_rng_c);
        let r = ss.curve.n;
        let g = ss.curve.g;
        let mut correct = 0usize;
        for t_idx in 0..cfg.ddh_tuples_per_k2_curve {
            let is_real = t_idx % 2 == 0;
            let a = p3_k2_rng_t.gen_range(2, r);
            let b = p3_k2_rng_t.gen_range(2, r);
            let ab = mod_mul(a, b, r);
            let t_scalar = if is_real {
                ab
            } else {
                let mut c = p3_k2_rng_t.gen_range(2, r);
                if c == ab {
                    c = if ab + 1 < r { ab + 1 } else { 1 };
                }
                c
            };
            let pa = ss.curve.mul(g, a);
            let pb = ss.curve.mul(g, b);
            let pt = ss.curve.mul(g, t_scalar);
            let lhs = distortion_tate_pairing(&ss, pa, pb);
            let rhs = distortion_tate_pairing(&ss, g, pt);
            let pred_real = lhs == rhs;
            let lbl = if is_real { 1u8 } else { 0u8 };
            let prd = if pred_real { 1u8 } else { 0u8 };
            p3_k2_scores.push(f64::from(prd));
            p3_k2_preds.push(prd);
            p3_k2_labels.push(lbl);
            p3_k2_tuples_total += 1;
            if pred_real == is_real {
                correct += 1;
                p3_k2_correct_total += 1;
            }
        }
        if correct == cfg.ddh_tuples_per_k2_curve {
            p3_k2_curves_broken += 1;
        }
        p3_k2_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"r\":{},\"cofactor\":{},\"correct\":{},\"total\":{}}}",
            idx, bits, ss.curve.p, r, ss.cofactor, correct, cfg.ddh_tuples_per_k2_curve
        ));
    }

    let p3_k2_auc = roc_auc(&p3_k2_scores, &p3_k2_labels);
    let p3_k2_mi_bc = binary_mi_bc(&p3_k2_preds, &p3_k2_labels);

    // ========================================================================
    // PANEL 3 & PANEL 4: 28 Cold Prime-Order Curves (12b..18b, 28,000 Tuples)
    // ========================================================================
    let mut p3_rng_c = SplitMix64::new(cfg.p3_cold_curve_seed);
    let mut p3_rng_t = SplitMix64::new(cfg.p3_cold_triples_seed);
    let mut p3_rng_d = SplitMix64::new(cfg.p3_ddh_seed);
    let mut p4_rng_q = SplitMix64::new(cfg.p4_rho_targets_seed);
    let mut p4_rng_r = SplitMix64::new(cfg.p4_rho_walks_seed);

    let mut p3_rows_json = Vec::new();
    let mut p3_cdh_scores_all = Vec::new();
    let mut p3_cdh_preds_all = Vec::new();
    let mut p3_cdh_labels_all = Vec::new();
    let mut p3_cdh_parity_preds_all = Vec::new();
    let mut p3_cdh_exact_xprod_hits = 0usize;
    let mut p3_cdh_exact_slope_hits = 0usize;
    let mut p3_cdh_exact_sum_hits = 0usize;
    let mut p3_cdh_exact_expected = 0.0f64;
    let mut p3_cdh_curves_broken = 0usize;

    let mut p3_ddh_scores_all = Vec::new();
    let mut p3_ddh_preds_all = Vec::new();
    let mut p3_ddh_labels_all = Vec::new();
    let mut p3_ddh_curves_broken = 0usize;
    let mut p3_ddh_max_abs_z = 0.0f64;

    let mut p3_affine_b8_hits_total = 0u64;
    let mut p3_affine_b8_expected_total = 0.0f64;
    let mut p3_affine_b2_hits_total = 0u64;
    let mut p3_affine_b2_expected_total = 0.0f64;
    let mut p3_affine_max_single_triple_hits = 0u64;

    // Panel 4 tracking
    let mut p4_cold_mw_solves = 0usize;
    let mut p4_cold_mw_queries_total = 0u64;
    let mut p4_rho_solves_total = 0usize;
    let mut p4_rho_verified_total = 0usize;
    let mut p4_rho_max_ram = 0u64;
    let mut p4_rho_ns = Vec::new();
    let mut p4_rho_steps_curve = Vec::new();
    let mut p4_rho_ops30_curve = Vec::new();

    let bonferroni_z = 3.124f64; // two-sided p < 0.05/28

    for (idx, &bits) in cfg.p3_cold_bits.iter().enumerate() {
        let curve = sample_prime_order_curve(bits, &mut p3_rng_c, |p, n| {
            multiplicative_order_mod(p % n, n) >= cfg.min_cold_embedding_degree
        });
        let n = curve.n;
        let p = curve.p;

        // ---- 3A: Cold Coordinate-Space CDH Non-Computability ----
        let cold_pred = ColdCoordCdhPredictor::new(curve);

        // Train OLS coordinate predictor on holdout training triples
        let mut tr_x = Vec::with_capacity(cfg.train_triples_per_cold_curve);
        let mut tr_y = Vec::with_capacity(cfg.train_triples_per_cold_curve);
        for _ in 0..cfg.train_triples_per_cold_curve {
            let a = p3_rng_t.gen_range(2, n - 1);
            let b = p3_rng_t.gen_range(2, n - 1);
            let ab = mod_mul(a, b, n);
            let pa = curve.mul(curve.g, a);
            let pb = curve.mul(curve.g, b);
            let pab = curve.mul(curve.g, ab);
            let lsb = match pab {
                EcPoint::Affine(x, _) => (x & 1) as f64,
                EcPoint::Inf => 0.0,
            };
            tr_x.push(extract_cdh_features(p, pa, pb));
            tr_y.push(lsb);
        }
        let w_cdh = fit_ridge_linear(&tr_x, &tr_y, 1e-3);

        let mut c_xprod_hits = 0usize;
        let mut c_slope_hits = 0usize;
        let mut c_sum_hits = 0usize;
        let mut c_cdh_scores = Vec::with_capacity(cfg.triples_per_cold_curve);
        let mut c_cdh_labels = Vec::with_capacity(cfg.triples_per_cold_curve);

        // Panel 3C tracking per curve
        let b8 = cfg.affine_coeff_bound;
        let b2 = cfg.small_affine_coeff_bound;
        let mut c_aff_b8_hits = 0u64;
        let mut c_aff_b2_hits = 0u64;
        let mut fixed_b2_counts = vec![0u64; 125]; // 5^3 = 125 fixed triples |c_i|<=2

        for _ in 0..cfg.triples_per_cold_curve {
            let a = p3_rng_t.gen_range(2, n - 1);
            let b = p3_rng_t.gen_range(2, n - 1);
            let ab = mod_mul(a, b, n);
            let pa = curve.mul(curve.g, a);
            let pb = curve.mul(curve.g, b);
            let pab = curve.mul(curve.g, ab);

            if cold_pred.predict_x_prod_lift(pa, pb) == pab {
                c_xprod_hits += 1;
            }
            if cold_pred.predict_slope_lift(pa, pb) == pab {
                c_slope_hits += 1;
            }
            if curve.add(pa, pb) == pab {
                c_sum_hits += 1;
            }

            let feat = extract_cdh_features(p, pa, pb);
            let score = dot(&w_cdh, &feat);
            let lsb = match pab {
                EcPoint::Affine(x, _) => (x & 1) as u8,
                EcPoint::Inf => 0,
            };
            let prd = if score >= 0.5 { 1u8 } else { 0u8 };
            let par_prd = match (pa, pb) {
                (EcPoint::Affine(xa, _), EcPoint::Affine(xb, _)) => {
                    let la = if legendre_symbol(xa, p) > 0 { 1u8 } else { 0u8 };
                    let lb = if legendre_symbol(xb, p) > 0 { 1u8 } else { 0u8 };
                    ((xa ^ xb) as u8 & 1) ^ la ^ lb
                }
                _ => 0,
            };
            c_cdh_scores.push(score);
            c_cdh_labels.push(lsb);
            p3_cdh_scores_all.push(score);
            p3_cdh_preds_all.push(prd);
            p3_cdh_parity_preds_all.push(par_prd);
            p3_cdh_labels_all.push(lsb);

            // 3C: Exhaustive |c_0|, |c_1|, |c_2| <= 8 check (17^3 = 4,913 affine combos)
            let b8u = b8 as u64;
            let b2u = b2 as u64;
            for c1 in -b8..=b8 {
                let sc1 = if c1 >= 0 { c1 as u64 } else { n - ((-c1) as u64) };
                let c1a = mod_mul(sc1, a, n);
                for c2 in -b8..=b8 {
                    let sc2 = if c2 >= 0 { c2 as u64 } else { n - ((-c2) as u64) };
                    let lin = mod_add(c1a, mod_mul(sc2, b, n), n);
                    let c0 = mod_sub(ab, lin, n);
                    if c0 <= b8u || c0 >= n - b8u {
                        c_aff_b8_hits += 1;
                        if c1.abs() <= b2 && c2.abs() <= b2 && (c0 <= b2u || c0 >= n - b2u) {
                            c_aff_b2_hits += 1;
                            let c0_signed = if c0 <= b2u {
                                c0 as i64
                            } else {
                                -((n - c0) as i64)
                            };
                            let tidx = ((c0_signed + b2) * 25 + (c1 + b2) * 5 + (c2 + b2)) as usize;
                            fixed_b2_counts[tidx] += 1;
                        }
                    }
                }
            }
        }

        let c_cdh_auc = roc_auc(&c_cdh_scores, &c_cdh_labels);
        if c_xprod_hits >= 3 || c_slope_hits >= 3 || c_sum_hits >= 3 {
            p3_cdh_curves_broken += 1;
        }
        p3_cdh_exact_xprod_hits += c_xprod_hits;
        p3_cdh_exact_slope_hits += c_slope_hits;
        p3_cdh_exact_sum_hits += c_sum_hits;
        p3_cdh_exact_expected += (cfg.triples_per_cold_curve as f64) / (n as f64);

        let exp_b8 = (cfg.triples_per_cold_curve as f64) * 4913.0 / (n as f64);
        let exp_b2 = (cfg.triples_per_cold_curve as f64) * 125.0 / (n as f64);
        p3_affine_b8_hits_total += c_aff_b8_hits;
        p3_affine_b8_expected_total += exp_b8;
        p3_affine_b2_hits_total += c_aff_b2_hits;
        p3_affine_b2_expected_total += exp_b2;
        if let Some(&mx) = fixed_b2_counts.iter().max() {
            if mx > p3_affine_max_single_triple_hits {
                p3_affine_max_single_triple_hits = mx;
            }
        }

        // ---- 3B: Cold DDH Indistinguishability ----
        let mut tr_ddh_x = Vec::with_capacity(cfg.train_triples_per_cold_curve);
        let mut tr_ddh_y = Vec::with_capacity(cfg.train_triples_per_cold_curve);
        for t_idx in 0..cfg.train_triples_per_cold_curve {
            let is_real = t_idx % 2 == 0;
            let a = p3_rng_d.gen_range(2, n - 1);
            let b = p3_rng_d.gen_range(2, n - 1);
            let ab = mod_mul(a, b, n);
            let ts = if is_real { ab } else { p3_rng_d.gen_range(2, n - 1) };
            let pa = curve.mul(curve.g, a);
            let pb = curve.mul(curve.g, b);
            let pt = curve.mul(curve.g, ts);
            tr_ddh_x.push(extract_ddh_features(p, curve.g, pa, pb, pt));
            tr_ddh_y.push(if is_real { 1.0 } else { 0.0 });
        }
        let w_ddh = fit_ridge_linear(&tr_ddh_x, &tr_ddh_y, 1e-3);

        let mut c_ddh_scores = Vec::with_capacity(cfg.ddh_tuples_per_cold_curve);
        let mut c_ddh_labels = Vec::with_capacity(cfg.ddh_tuples_per_cold_curve);
        let mut c_ddh_correct = 0usize;
        for t_idx in 0..cfg.ddh_tuples_per_cold_curve {
            let is_real = t_idx % 2 == 0;
            let a = p3_rng_d.gen_range(2, n - 1);
            let b = p3_rng_d.gen_range(2, n - 1);
            let ab = mod_mul(a, b, n);
            let ts = if is_real {
                ab
            } else {
                let mut c = p3_rng_d.gen_range(2, n - 1);
                if c == ab {
                    c = if ab + 1 < n { ab + 1 } else { 1 };
                }
                c
            };
            let pa = curve.mul(curve.g, a);
            let pb = curve.mul(curve.g, b);
            let pt = curve.mul(curve.g, ts);
            let feat = extract_ddh_features(p, curve.g, pa, pb, pt);
            let score = dot(&w_ddh, &feat);
            let prd = if score >= 0.5 { 1u8 } else { 0u8 };
            let lbl = if is_real { 1u8 } else { 0u8 };
            if prd == lbl {
                c_ddh_correct += 1;
            }
            c_ddh_scores.push(score);
            c_ddh_labels.push(lbl);
            p3_ddh_scores_all.push(score);
            p3_ddh_preds_all.push(prd);
            p3_ddh_labels_all.push(lbl);
        }
        let c_ddh_acc = c_ddh_correct as f64 / cfg.ddh_tuples_per_cold_curve as f64;
        let c_ddh_z = (c_ddh_acc - 0.5) / (0.25 / cfg.ddh_tuples_per_cold_curve as f64).sqrt();
        if c_ddh_z.abs() > p3_ddh_max_abs_z {
            p3_ddh_max_abs_z = c_ddh_z.abs();
        }
        if c_ddh_z.abs() > bonferroni_z {
            p3_ddh_curves_broken += 1;
        }
        let c_ddh_auc = roc_auc(&c_ddh_scores, &c_ddh_labels);

        // ---- Panel 4: Cold Maurer-Wolf Probe (cold coordinate CDH predictor) ----
        let aux_cold = find_smooth_aux_curve(n, cfg.aux_smooth_bound, &mut p4_rng_q);
        let k_probe = p4_rng_q.gen_range(2, n - 1);
        let q_probe = curve.mul(curve.g, k_probe);
        let mut cold_oracle = ColdCoordCdhPredictor::new(curve);
        let cold_mw = solve_maurer_wolf(&curve, &aux_cold, q_probe, &mut cold_oracle, 8);
        if cold_mw.solved {
            p4_cold_mw_solves += 1;
        }
        p4_cold_mw_queries_total += cold_mw.cdh_queries;

        // ---- Panel 4: Cold W=16 Pollard Rho (4 targets/curve = 112 total) ----
        let mut curve_rho_steps = 0u64;
        let mut curve_rho_ops30 = 0u64;
        for _ in 0..cfg.rho_targets_per_cold_curve {
            let kt = p4_rng_q.gen_range(2, n - 1);
            let qt = curve.mul(curve.g, kt);
            let rs = p4_rng_r.next_u64();
            let ro = solve_pollard_rho_w16(&curve, qt, rs);
            p4_rho_solves_total += 1;
            assert!(ro.solved && ro.k_rec == kt, "Panel 4 rho failed on curve {idx}");
            p4_rho_verified_total += 1;
            if ro.peak_bytes > p4_rho_max_ram {
                p4_rho_max_ram = ro.peak_bytes;
            }
            curve_rho_steps += ro.steps;
            curve_rho_ops30 += ro.ops30;
        }
        let mean_steps = curve_rho_steps as f64 / cfg.rho_targets_per_cold_curve as f64;
        let mean_ops30 = curve_rho_ops30 as f64 / cfg.rho_targets_per_cold_curve as f64;
        p4_rho_ns.push(n as f64);
        p4_rho_steps_curve.push(mean_steps);
        p4_rho_ops30_curve.push(mean_ops30);

        p3_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"cdh_xprod_hits\":{},\"cdh_slope_hits\":{},\"cdh_sum_hits\":{},\"cdh_auc\":{:.6},\"ddh_acc\":{:.6},\"ddh_auc\":{:.6},\"ddh_z\":{:.4},\"aff_b8_hits\":{},\"aff_b8_expected\":{:.4},\"aff_b2_hits\":{},\"cold_mw_solved\":{},\"rho_mean_steps\":{:.2},\"rho_mean_ops30\":{:.2}}}",
            idx, bits, p, n, c_xprod_hits, c_slope_hits, c_sum_hits, c_cdh_auc,
            c_ddh_acc, c_ddh_auc, c_ddh_z, c_aff_b8_hits, exp_b8, c_aff_b2_hits,
            cold_mw.solved, mean_steps, mean_ops30
        ));
    }

    let p3_cdh_auc_all = roc_auc(&p3_cdh_scores_all, &p3_cdh_labels_all);
    let p3_cdh_mi_bc_all = binary_mi_bc(&p3_cdh_preds_all, &p3_cdh_labels_all);
    let p3_cdh_parity_mi_bc = binary_mi_bc(&p3_cdh_parity_preds_all, &p3_cdh_labels_all);
    let p3_ddh_auc_all = roc_auc(&p3_ddh_scores_all, &p3_ddh_labels_all);
    let p3_ddh_mi_bc_all = binary_mi_bc(&p3_ddh_preds_all, &p3_ddh_labels_all);
    let p3_aff_b8_z = (p3_affine_b8_hits_total as f64 - p3_affine_b8_expected_total)
        / p3_affine_b8_expected_total.sqrt();
    let p3_aff_b2_z = (p3_affine_b2_hits_total as f64 - p3_affine_b2_expected_total)
        / p3_affine_b2_expected_total.sqrt();

    let p4_rho_steps_ols = ols_log2(&p4_rho_ns, &p4_rho_steps_curve);
    let p4_rho_ops30_ols = ols_log2(&p4_rho_ns, &p4_rho_ops30_curve);
    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Emit JSON results
    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-MAURER-WOLF-CDH-DLP-AUXILIARY-CURVE-WALL-20261225\",\n",
            "  \"expspec_id\": \"EXP-PCDH-001\",\n",
            "  \"wall_s\": {wall_s:.4},\n",
            "  \"panel1_summary\": {{\n",
            "    \"total_curves\": {p1_tot},\n",
            "    \"verified_solves\": {p1_ver},\n",
            "    \"rho_verified_solves\": {p1_rho_ver},\n",
            "    \"nonsmooth_both_nm1_np1\": {p1_nsm},\n",
            "    \"max_aux_lpf\": {p1_max_lpf},\n",
            "    \"mw_cdh_queries_ols\": {p1_mw_q},\n",
            "    \"mw_total_ops_ols\": {p1_mw_tot},\n",
            "    \"rho_steps_ols\": {p1_rho_st},\n",
            "    \"rho_ops30_ols\": {p1_rho_op},\n",
            "    \"curves_18_20b\": {p1_c18},\n",
            "    \"mw_beats_rho_steps_18_20b\": {p1_b18_st},\n",
            "    \"mw_beats_rho_ops30_18_20b\": {p1_b18_op}\n",
            "  }},\n",
            "  \"panel1_rows\": [\n    {p1_rows}\n  ],\n",
            "  \"panel2_summary\": {{\n",
            "    \"total_curves\": {p2_tot},\n",
            "    \"verified_solves\": {p2_ver},\n",
            "    \"db_cdh_queries_ols\": {p2_db_ols},\n",
            "    \"sqdh_triples_total\": {p2_sq_tot},\n",
            "    \"sqdh_triples_verified\": {p2_sq_ver}\n",
            "  }},\n",
            "  \"panel2_rows\": [\n    {p2_rows}\n  ],\n",
            "  \"panel3_summary\": {{\n",
            "    \"cold_curves\": {p3_c},\n",
            "    \"cold_triples_total\": {p3_trip},\n",
            "    \"cdh_exact_xprod_hits\": {p3_xh},\n",
            "    \"cdh_exact_slope_hits\": {p3_sh},\n",
            "    \"cdh_exact_sum_hits\": {p3_sumh},\n",
            "    \"cdh_exact_expected_random\": {p3_exh:.4},\n",
            "    \"cdh_curves_broken\": {p3_cdh_brk},\n",
            "    \"cdh_bit_auc\": {p3_cdh_auc:.6},\n",
            "    \"cdh_bit_mi_bc\": {p3_cdh_mi:.6},\n",
            "    \"cdh_parity_mi_bc\": {p3_cdh_pmi:.6},\n",
            "    \"ddh_cold_tuples_total\": {p3_ddh_tot},\n",
            "    \"ddh_cold_curves_broken\": {p3_ddh_brk},\n",
            "    \"ddh_cold_auc\": {p3_ddh_auc:.6},\n",
            "    \"ddh_cold_mi_bc\": {p3_ddh_mi:.6},\n",
            "    \"ddh_cold_max_abs_z\": {p3_ddh_z:.4},\n",
            "    \"k2_pairing_curves\": {p3_k2_c},\n",
            "    \"k2_pairing_curves_broken\": {p3_k2_brk},\n",
            "    \"k2_pairing_tuples_total\": {p3_k2_tot},\n",
            "    \"k2_pairing_correct\": {p3_k2_ok},\n",
            "    \"k2_pairing_auc\": {p3_k2_auc:.6},\n",
            "    \"k2_pairing_mi_bc\": {p3_k2_mi:.6},\n",
            "    \"affine_b8_hits\": {p3_b8_h},\n",
            "    \"affine_b8_expected\": {p3_b8_e:.4},\n",
            "    \"affine_b8_z\": {p3_b8_z:.4},\n",
            "    \"affine_b2_hits\": {p3_b2_h},\n",
            "    \"affine_b2_expected\": {p3_b2_e:.4},\n",
            "    \"affine_b2_z\": {p3_b2_z:.4},\n",
            "    \"affine_b2_max_single_triple_hits\": {p3_b2_mx}\n",
            "  }},\n",
            "  \"panel3_k2_rows\": [\n    {p3_k2_rows}\n  ],\n",
            "  \"panel3_cold_rows\": [\n    {p3_rows}\n  ],\n",
            "  \"panel4_summary\": {{\n",
            "    \"maurer_wolf_control_verified\": {p1_ver},\n",
            "    \"den_boer_control_verified\": {p2_ver},\n",
            "    \"cold_rho_solves_total\": {p4_rho_tot},\n",
            "    \"cold_rho_solves_verified\": {p4_rho_ver},\n",
            "    \"cold_rho_max_ram_bytes\": {p4_rho_ram},\n",
            "    \"cold_rho_steps_ols\": {p4_rho_st},\n",
            "    \"cold_rho_ops30_ols\": {p4_rho_op},\n",
            "    \"cold_mw_probe_solves\": {p4_cmw_s},\n",
            "    \"cold_mw_probe_curves\": {p3_c},\n",
            "    \"cold_mw_probe_queries_total\": {p4_cmw_q},\n",
            "    \"cold_ddh_curves_broken\": {p3_ddh_brk},\n",
            "    \"k2_pairing_curves_broken\": {p3_k2_brk}\n",
            "  }}\n",
            "}}\n"
        ),
        wall_s = total_wall_s,
        p1_tot = cfg.p1_bits.len(),
        p1_ver = p1_verified,
        p1_rho_ver = p1_rho_verified,
        p1_nsm = p1_nonsmooth_both,
        p1_max_lpf = p1_max_aux_lpf,
        p1_mw_q = fmt_ols(&p1_mw_q_ols),
        p1_mw_tot = fmt_ols(&p1_mw_tot_ols),
        p1_rho_st = fmt_ols(&p1_rho_steps_ols),
        p1_rho_op = fmt_ols(&p1_rho_ops30_ols),
        p1_c18 = p1_18_20_count,
        p1_b18_st = p1_beats_rho_18_20_steps,
        p1_b18_op = p1_beats_rho_18_20_ops,
        p1_rows = p1_rows_json.join(",\n    "),
        p2_tot = cfg.p2_bits.len(),
        p2_ver = p2_verified,
        p2_db_ols = fmt_ols(&p2_db_ols),
        p2_sq_tot = p2_sqdh_total,
        p2_sq_ver = p2_sqdh_verified,
        p2_rows = p2_rows_json.join(",\n    "),
        p3_c = cfg.p3_cold_bits.len(),
        p3_trip = cfg.p3_cold_bits.len() * cfg.triples_per_cold_curve,
        p3_xh = p3_cdh_exact_xprod_hits,
        p3_sh = p3_cdh_exact_slope_hits,
        p3_sumh = p3_cdh_exact_sum_hits,
        p3_exh = p3_cdh_exact_expected,
        p3_cdh_brk = p3_cdh_curves_broken,
        p3_cdh_auc = p3_cdh_auc_all,
        p3_cdh_mi = p3_cdh_mi_bc_all,
        p3_cdh_pmi = p3_cdh_parity_mi_bc,
        p3_ddh_tot = cfg.p3_cold_bits.len() * cfg.ddh_tuples_per_cold_curve,
        p3_ddh_brk = p3_ddh_curves_broken,
        p3_ddh_auc = p3_ddh_auc_all,
        p3_ddh_mi = p3_ddh_mi_bc_all,
        p3_ddh_z = p3_ddh_max_abs_z,
        p3_k2_c = cfg.p3_k2_bits.len(),
        p3_k2_brk = p3_k2_curves_broken,
        p3_k2_tot = p3_k2_tuples_total,
        p3_k2_ok = p3_k2_correct_total,
        p3_k2_auc = p3_k2_auc,
        p3_k2_mi = p3_k2_mi_bc,
        p3_b8_h = p3_affine_b8_hits_total,
        p3_b8_e = p3_affine_b8_expected_total,
        p3_b8_z = p3_aff_b8_z,
        p3_b2_h = p3_affine_b2_hits_total,
        p3_b2_e = p3_affine_b2_expected_total,
        p3_b2_z = p3_aff_b2_z,
        p3_b2_mx = p3_affine_max_single_triple_hits,
        p3_k2_rows = p3_k2_rows_json.join(",\n    "),
        p3_rows = p3_rows_json.join(",\n    "),
        p4_rho_tot = p4_rho_solves_total,
        p4_rho_ver = p4_rho_verified_total,
        p4_rho_ram = p4_rho_max_ram,
        p4_rho_st = fmt_ols(&p4_rho_steps_ols),
        p4_rho_op = fmt_ols(&p4_rho_ops30_ols),
        p4_cmw_s = p4_cold_mw_solves,
        p4_cmw_q = p4_cold_mw_queries_total,
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_path, json).expect("failed to write output JSON");
    println!(
        "Wave 96B complete in {:.3}s | P1 MW {}/{} (slope {:.4} vs rho {:.4}) | P2 DB {}/{} (slope {:.4}) SQDH {}/{} | P3 cold CDH brk {}/{} DDH brk {}/{} (AUC {:.4}) vs k=2 pairing {}/{} (AUC {:.4}) | P4 cold rho {}/{} cold MW {}/{}",
        total_wall_s,
        p1_verified, cfg.p1_bits.len(), p1_mw_q_ols.slope, p1_rho_steps_ols.slope,
        p2_verified, cfg.p2_bits.len(), p2_db_ols.slope, p2_sqdh_verified, p2_sqdh_total,
        p3_cdh_curves_broken, cfg.p3_cold_bits.len(),
        p3_ddh_curves_broken, cfg.p3_cold_bits.len(), p3_ddh_auc_all,
        p3_k2_curves_broken, cfg.p3_k2_bits.len(), p3_k2_auc,
        p4_rho_verified_total, p4_rho_solves_total,
        p4_cold_mw_solves, cfg.p3_cold_bits.len()
    );
}
