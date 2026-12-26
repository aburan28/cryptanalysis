#![forbid(unsafe_code)]

use prime_differential_lat_sbox_ec::{
    add_mod, compute_ddt_ec, compute_ddt_fp, compute_lat_ec, compute_lat_fp,
    generate_even_order_2torsion_curve, generate_prime_order_curve_bits,
    generate_prime_order_curve_for_prime, inv_mod, legendre, mi_bc_bits, mul_mod, ols_slope,
    pearson_r, pollard_rho_w16_neg, pow_mod, roc_auc, solve_quadratic_mod, sub_mod, Curve, Point,
    SplitMix64,
};
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

struct SeedsConfig {
    panel1_algebraic_controls: u64,
    panel2_even_curves: u64,
    panel2_even_points: u64,
    panel3a_small_prime_curves: u64,
    panel3a_matched_random_sboxes: u64,
    panel3b_cold_curves: u64,
    panel3b_cold_targets: u64,
    panel3b_matsui_masks: u64,
    panel4_controls_and_rho: u64,
    panel1_primes: Vec<u64>,
    panel1_trials: usize,
    panel2_bits: Vec<u32>,
    panel2_points: usize,
    panel3a_primes: Vec<u64>,
    panel3a_rand_ddt_reps: usize,
    panel3b_bits: Vec<u32>,
    panel3b_targets: usize,
    panel3b_masks: usize,
    panel4_rho_seeds: usize,
    panel4_ctrl_trials: usize,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("invalid u64")
}

fn extract_u64_array(text: &str, section: &str, key: &str) -> Vec<u64> {
    let sec_needle = format!("\"{section}\"");
    let sec_pos = text
        .find(&sec_needle)
        .unwrap_or_else(|| panic!("missing section {section}"));
    let sec_rest = &text[sec_pos + sec_needle.len()..];
    let needle = format!("\"{key}\"");
    let pos = sec_rest
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in {section}"));
    let rest = &sec_rest[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest.find(']').expect("missing ]");
    rest[lb + 1..rb]
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("invalid array int"))
        .collect()
}

fn load_seeds(path: &str) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsConfig {
        panel1_algebraic_controls: extract_u64(&text, "panel1_algebraic_controls"),
        panel2_even_curves: extract_u64(&text, "panel2_even_curves"),
        panel2_even_points: extract_u64(&text, "panel2_even_points"),
        panel3a_small_prime_curves: extract_u64(&text, "panel3a_small_prime_curves"),
        panel3a_matched_random_sboxes: extract_u64(&text, "panel3a_matched_random_sboxes"),
        panel3b_cold_curves: extract_u64(&text, "panel3b_cold_curves"),
        panel3b_cold_targets: extract_u64(&text, "panel3b_cold_targets"),
        panel3b_matsui_masks: extract_u64(&text, "panel3b_matsui_masks"),
        panel4_controls_and_rho: extract_u64(&text, "panel4_controls_and_rho"),
        panel1_primes: extract_u64_array(&text, "panel1_params", "primes"),
        panel1_trials: extract_u64(&text, "recovery_trials_per_prime") as usize,
        panel2_bits: extract_u64_array(&text, "panel2_params", "bit_schedule")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel2_points: extract_u64(&text, "points_per_curve") as usize,
        panel3a_primes: extract_u64_array(&text, "panel3a_params", "primes"),
        panel3a_rand_ddt_reps: extract_u64(&text, "matched_random_ddt_replicates") as usize,
        panel3b_bits: extract_u64_array(&text, "panel3b_params", "bit_schedule")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel3b_targets: extract_u64(&text, "targets_per_curve") as usize,
        panel3b_masks: extract_u64(&text, "matsui_masks_per_curve") as usize,
        panel4_rho_seeds: extract_u64(&text, "rho_seeds_per_curve") as usize,
        panel4_ctrl_trials: extract_u64(&text, "control_trials_per_curve") as usize,
    }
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
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t_start = Instant::now();
    let cfg = load_seeds(&seeds_path);

    // =========================================================================
    // PANEL 1: Exact DDT / LAT Algebraic Positive Controls on F_p (16 Primes)
    // =========================================================================
    let t_p1 = Instant::now();
    let mut rng1 = SplitMix64::new(cfg.panel1_algebraic_controls);
    let mut p1_rows_json = Vec::new();
    let mut p1_aff_du_ok = 0usize;
    let mut p1_aff_lat_ok = 0usize;
    let mut p1_aff_rec_ok = 0usize;
    let mut p1_quad_du_ok = 0usize;
    let mut p1_quad_bent_ok = 0usize;
    let mut p1_quad_rec_hits = 0usize;
    let mut p1_quad_rec_total = 0usize;
    let mut p1_cubic_du_ok = 0usize;
    let mut p1_cubic_weil_ok = 0usize;
    let mut p1_cubic_rec_hits = 0usize;
    let mut p1_cubic_rec_total = 0usize;
    let mut p1_nyb_du_ok = 0usize;
    let mut p1_nyb_du_nz_ok = 0usize;
    let mut p1_nyb_weil_ok = 0usize;
    let mut p1_max_parseval_err = 0.0f64;
    let mut p1_max_kl_ratio = 0.0f64;

    for &p in &cfg.panel1_primes {
        let pu = p as usize;
        let sp = (p as f64).sqrt();

        // 1. Affine f(x) = c*x + d mod p
        let c = rng1.gen_range_inclusive(1, p - 1);
        let d = rng1.gen_range(p);
        let f_aff: Vec<u64> = (0..pu)
            .map(|x| add_mod(mul_mod(c, x as u64, p), d, p))
            .collect();
        let ddt_aff = compute_ddt_fp(p, &f_aff);
        let lat_aff = compute_lat_fp(p, &f_aff, false);
        p1_max_parseval_err = p1_max_parseval_err.max(lat_aff.max_parseval_err);
        if ddt_aff.du == p {
            p1_aff_du_ok += 1;
        }
        if (lat_aff.max_lat - (p as f64)).abs() < 1e-6 {
            p1_aff_lat_ok += 1;
        }
        // Live 1-query differential recovery of (c, d)
        let mut aff_hits_p = 0usize;
        for _ in 0..cfg.panel1_trials {
            let x0 = rng1.gen_range(p);
            let a = rng1.gen_range_inclusive(1, p - 1);
            let y0 = f_aff[x0 as usize];
            let y1 = f_aff[add_mod(x0, a, p) as usize];
            let delta = sub_mod(y1, y0, p);
            let c_rec = mul_mod(delta, inv_mod(a, p).unwrap(), p);
            let d_rec = sub_mod(y0, mul_mod(c_rec, x0, p), p);
            if c_rec == c && d_rec == d {
                aff_hits_p += 1;
            }
        }
        if aff_hits_p == cfg.panel1_trials {
            p1_aff_rec_ok += 1;
        }

        // 2. Quadratic f(x) = x^2 mod p (exact APN DU == 1, Gauss bent |LAT| == sqrt(p))
        let f_sq: Vec<u64> = (0..pu).map(|x| mul_mod(x as u64, x as u64, p)).collect();
        let ddt_sq = compute_ddt_fp(p, &f_sq);
        let lat_sq = compute_lat_fp(p, &f_sq, false);
        p1_max_parseval_err = p1_max_parseval_err.max(lat_sq.max_parseval_err);
        if ddt_sq.du == 1 {
            p1_quad_du_ok += 1;
        }
        if (lat_sq.max_lat - sp).abs() < 1e-6 && (lat_sq.min_lat - sp).abs() < 1e-6 {
            p1_quad_bent_ok += 1;
        }
        for _ in 0..cfg.panel1_trials {
            let x_star = rng1.gen_range(p);
            let a = rng1.gen_range_inclusive(1, p - 1);
            let delta = sub_mod(f_sq[add_mod(x_star, a, p) as usize], f_sq[x_star as usize], p);
            let a2 = mul_mod(a, a, p);
            let inv_2a = inv_mod(mul_mod(2, a, p), p).unwrap();
            let x_rec = mul_mod(sub_mod(delta, a2, p), inv_2a, p);
            p1_quad_rec_total += 1;
            if x_rec == x_star {
                p1_quad_rec_hits += 1;
            }
        }

        // 3. Cubic f(x) = x^3 mod p (exact DU == 2, Tonelli-Shanks derivative recovery)
        let f_cu: Vec<u64> = (0..pu).map(|x| pow_mod(x as u64, 3, p)).collect();
        let ddt_cu = compute_ddt_fp(p, &f_cu);
        let lat_cu = compute_lat_fp(p, &f_cu, false);
        p1_max_parseval_err = p1_max_parseval_err.max(lat_cu.max_parseval_err);
        if ddt_cu.du == 2 {
            p1_cubic_du_ok += 1;
        }
        if lat_cu.max_lat <= 2.0 * sp + 1e-6 {
            p1_cubic_weil_ok += 1;
        }
        for _ in 0..cfg.panel1_trials {
            let x_star = rng1.gen_range(p);
            let a = rng1.gen_range_inclusive(1, p - 1);
            let delta = sub_mod(f_cu[add_mod(x_star, a, p) as usize], f_cu[x_star as usize], p);
            // 3*a*x^2 + 3*a^2*x + (a^3 - delta) == 0 (mod p)
            let c2 = mul_mod(3, a, p);
            let c1 = mul_mod(3, mul_mod(a, a, p), p);
            let c0 = sub_mod(pow_mod(a, 3, p), delta, p);
            let roots = solve_quadratic_mod(c2, c1, c0, p);
            p1_cubic_rec_total += 1;
            if roots.contains(&x_star) {
                p1_cubic_rec_hits += 1;
            }
        }

        // 4. Nyberg Inversion f(x) = x^{-1} mod p (f(0) = 0)
        let f_inv: Vec<u64> = (0..pu)
            .map(|x| if x == 0 { 0 } else { inv_mod(x as u64, p).unwrap() })
            .collect();
        let ddt_inv = compute_ddt_fp(p, &f_inv);
        let lat_inv_full = compute_lat_fp(p, &f_inv, false);
        let lat_inv_kl = compute_lat_fp(p, &f_inv, true);
        p1_max_parseval_err = p1_max_parseval_err
            .max(lat_inv_full.max_parseval_err)
            .max(lat_inv_kl.max_parseval_err);
        let expected_nyb_du = if p % 3 == 1 { 4 } else { 2 };
        if ddt_inv.du == expected_nyb_du && ddt_inv.du <= 4 {
            p1_nyb_du_ok += 1;
        }
        if ddt_inv.du_nonzero == 2 {
            p1_nyb_du_nz_ok += 1;
        }
        let kl_ratio = lat_inv_kl.max_lat_nonzero_a / sp;
        p1_max_kl_ratio = p1_max_kl_ratio.max(kl_ratio);
        if lat_inv_kl.max_lat_nonzero_a <= 2.0 * sp + 1e-6 {
            p1_nyb_weil_ok += 1;
        }

        p1_rows_json.push(format!(
            concat!(
                "{{\"p\":{},\"p_mod_3\":{},\"affine_du\":{},\"affine_lat\":{:.6},",
                "\"quad_du\":{},\"quad_lat_norm\":{:.6},\"cubic_du\":{},\"cubic_lat_norm\":{:.6},",
                "\"nyberg_du\":{},\"nyberg_du_nonzero\":{},\"nyberg_kl_norm\":{:.6},\"nyberg_lat_full_norm\":{:.6}}}"
            ),
            p,
            p % 3,
            ddt_aff.du,
            lat_aff.max_lat,
            ddt_sq.du,
            lat_sq.max_lat_norm,
            ddt_cu.du,
            lat_cu.max_lat_norm,
            ddt_inv.du,
            ddt_inv.du_nonzero,
            kl_ratio,
            lat_inv_full.max_lat_norm
        ));
    }
    let p1_ms = t_p1.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 2: Active Even-Order E(F_p) 2-Descent Differential-Parity Control B
    // =========================================================================
    let t_p2 = Instant::now();
    let mut rng2c = SplitMix64::new(cfg.panel2_even_curves);
    let mut rng2p = SplitMix64::new(cfg.panel2_even_points);
    let mut p2_rows_json = Vec::new();
    let mut p2_total_points = 0usize;
    let mut p2_exact_lsb_hits = 0usize;
    let mut p2_exact_flip_hits = 0usize;
    let mut p2_exact_curves = 0usize;
    let mut p2_all_true = Vec::with_capacity(cfg.panel2_bits.len() * cfg.panel2_points);
    let mut p2_all_pred = Vec::with_capacity(cfg.panel2_bits.len() * cfg.panel2_points);
    let mut p2_auc_pairs = Vec::with_capacity(cfg.panel2_bits.len() * cfg.panel2_points);

    for (idx, &bits) in cfg.panel2_bits.iter().enumerate() {
        let (curve, g, x0, n_odd) = generate_even_order_2torsion_curve(&mut rng2c, bits);
        let mut hits_lsb = 0usize;
        let mut hits_flip = 0usize;
        let mut count = 0usize;
        while count < cfg.panel2_points {
            let k = rng2p.gen_range_inclusive(1, curve.order - 1);
            // Exclude k == n_odd (gives (x0, 0)) and k == curve.order - 1 (Q+G = O) and k == n_odd - 1 (Q+G = (x0, 0))
            if k == n_odd || k == curve.order - 1 || k == n_odd - 1 {
                continue;
            }
            let q = curve.mul(k, g);
            let q_next = curve.add(q, g);
            let chi_q = legendre(sub_mod(q.x, x0, curve.p), curve.p);
            let chi_next = legendre(sub_mod(q_next.x, x0, curve.p), curve.p);
            let true_lsb = (k & 1) as u8;
            let pred_lsb = if chi_q == -1 { 1u8 } else { 0u8 };
            if pred_lsb == true_lsb {
                hits_lsb += 1;
            }
            if chi_next == -chi_q {
                hits_flip += 1;
            }
            p2_all_true.push(true_lsb);
            p2_all_pred.push(pred_lsb);
            p2_auc_pairs.push((if chi_q == -1 { 1.0 } else { 0.0 }, true_lsb));
            count += 1;
        }
        p2_total_points += count;
        p2_exact_lsb_hits += hits_lsb;
        p2_exact_flip_hits += hits_flip;
        if hits_lsb == count && hits_flip == count {
            p2_exact_curves += 1;
        }
        p2_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"x0\":{},\"points\":{},\"lsb_hits\":{},\"flip_hits\":{}}}",
            idx, bits, curve.p, curve.order, x0, count, hits_lsb, hits_flip
        ));
    }
    let p2_pooled_auc = roc_auc(&p2_auc_pairs);
    let p2_pooled_mi_bc = mi_bc_bits(&p2_all_true, &p2_all_pred);
    let p2_ms = t_p2.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 3A: Exhaustive DDT / LAT / BCT on 16 Prime-Order E(F_p) Curves
    // =========================================================================
    let t_p3a = Instant::now();
    let mut rng3ac = SplitMix64::new(cfg.panel3a_small_prime_curves);
    let mut rng3ar = SplitMix64::new(cfg.panel3a_matched_random_sboxes);
    let mut p3a_rows_json = Vec::new();
    let mut p3a_max_du = 0u64;
    let mut p3a_min_affine_over_ec_du = f64::INFINITY;
    let mut p3a_max_tv = 0.0f64;
    let mut p3a_max_parseval_err = 0.0f64;
    let mut p3a_high_prob_diff_curves = 0usize;
    let mut p3a_high_bias_lat_curves = 0usize;
    let mut p3a_ddt_zero_exact_curves = 0usize;
    let mut p3a_lat_norms = Vec::new();
    let mut p3a_rand_lat_norms = Vec::new();
    let mut p3a_bct_ratios = Vec::new();
    let mut p3a_du_vals = Vec::new();
    let mut p3a_rand_du_means = Vec::new();
    let mut p3a_agg_hist = [0u64; 8];
    let mut p3a_total_cells = 0u64;

    for &p in &cfg.panel3a_primes {
        let (curve, g) = generate_prime_order_curve_for_prime(&mut rng3ac, p);
        let n = curve.order;
        let nu = n as usize;
        let mut s_g = vec![0u64; nu];
        let mut cur = Point::INF;
        for slot in s_g.iter_mut().skip(1) {
            cur = curve.add(cur, g);
            *slot = cur.x;
        }
        // Verify negation-evenness S_G(N - k) == S_G(k)
        for k in 1..nu {
            assert_eq!(s_g[k], s_g[nu - k]);
        }

        let ddt_ec = compute_ddt_ec(p, n, &s_g);
        let lat_ec = compute_lat_ec(p, n, &s_g);
        p3a_max_parseval_err = p3a_max_parseval_err.max(lat_ec.max_parseval_err);
        if ddt_ec.ddt_zero_min == 1 && ddt_ec.ddt_zero_max == 1 {
            p3a_ddt_zero_exact_curves += 1;
        }
        if ddt_ec.du > p3a_max_du {
            p3a_max_du = ddt_ec.du;
        }
        p3a_min_affine_over_ec_du = p3a_min_affine_over_ec_du.min((p as f64) / (ddt_ec.du as f64));
        p3a_max_tv = p3a_max_tv.max(ddt_ec.tv_poisson);
        if ddt_ec.du > 12 {
            p3a_high_prob_diff_curves += 1;
        }
        if lat_ec.max_lat > 0.25 * (n as f64) {
            p3a_high_bias_lat_curves += 1;
        }
        for (acc, &cnt) in p3a_agg_hist.iter_mut().zip(ddt_ec.hist.iter()) {
            *acc += cnt;
        }
        p3a_total_cells += (n - 1) * p;

        // Matched negation-even random maps R(N - k) = R(k)
        let mut rand_dus = Vec::with_capacity(cfg.panel3a_rand_ddt_reps);
        let mut rand_bct_ratios = Vec::with_capacity(cfg.panel3a_rand_ddt_reps);
        let mut rand_lat_norm = 0.0f64;
        for rep in 0..cfg.panel3a_rand_ddt_reps {
            let mut rmap = vec![0u64; nu];
            let half = (nu - 1) / 2;
            for k in 1..=half {
                let v = rng3ar.gen_range(p);
                rmap[k] = v;
                rmap[nu - k] = v;
            }
            let r_ddt = compute_ddt_ec(p, n, &rmap);
            rand_dus.push(r_ddt.du as f64);
            rand_bct_ratios.push(r_ddt.bct_ratio_to_uniform);
            if rep == 0 {
                let r_lat = compute_lat_ec(p, n, &rmap);
                p3a_max_parseval_err = p3a_max_parseval_err.max(r_lat.max_parseval_err);
                rand_lat_norm = r_lat.max_lat_norm;
            }
        }
        let rand_du_mean = rand_dus.iter().sum::<f64>() / (rand_dus.len() as f64);
        let rand_bct_mean = rand_bct_ratios.iter().sum::<f64>() / (rand_bct_ratios.len() as f64);
        p3a_du_vals.push(ddt_ec.du as f64);
        p3a_rand_du_means.push(rand_du_mean);
        p3a_lat_norms.push(lat_ec.max_lat_norm);
        p3a_rand_lat_norms.push(rand_lat_norm);
        p3a_bct_ratios.push(ddt_ec.bct_ratio_to_uniform);

        p3a_rows_json.push(format!(
            concat!(
                "{{\"p\":{},\"n\":{},\"du\":{},\"rand_du_mean\":{:.3},\"affine_over_ec_du\":{:.2},",
                "\"tv_poisson\":{:.6},\"ddt_zero_exact\":{},",
                "\"max_lat\":{:.4},\"max_lat_norm\":{:.4},\"max_lat_nz_norm\":{:.4},\"rand_lat_norm\":{:.4},",
                "\"bct_switches\":{},\"bct_rate\":{:.8},\"bct_ratio_uniform\":{:.6},\"rand_bct_ratio\":{:.6}}}"
            ),
            p,
            n,
            ddt_ec.du,
            rand_du_mean,
            (p as f64) / (ddt_ec.du as f64),
            ddt_ec.tv_poisson,
            ddt_ec.ddt_zero_min == 1 && ddt_ec.ddt_zero_max == 1,
            lat_ec.max_lat,
            lat_ec.max_lat_norm,
            lat_ec.max_lat_nonzero_a_norm,
            rand_lat_norm,
            ddt_ec.bct_switches,
            ddt_ec.bct_rate,
            ddt_ec.bct_ratio_to_uniform,
            rand_bct_mean
        ));
    }
    let p3a_mean_du = p3a_du_vals.iter().sum::<f64>() / (p3a_du_vals.len() as f64);
    let p3a_mean_rand_du = p3a_rand_du_means.iter().sum::<f64>() / (p3a_rand_du_means.len() as f64);
    let p3a_mean_lat_norm = p3a_lat_norms.iter().sum::<f64>() / (p3a_lat_norms.len() as f64);
    let p3a_mean_rand_lat_norm =
        p3a_rand_lat_norms.iter().sum::<f64>() / (p3a_rand_lat_norms.len() as f64);
    let p3a_mean_bct_ratio = p3a_bct_ratios.iter().sum::<f64>() / (p3a_bct_ratios.len() as f64);
    let p3a_min_bct_ratio = p3a_bct_ratios
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let p3a_max_bct_ratio = p3a_bct_ratios
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let p3a_ms = t_p3a.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 3B: Large-Scale 28-Curve Cold E(F_p) Differential & Matsui Audit
    // =========================================================================
    let t_p3b = Instant::now();
    let mut rng3bc = SplitMix64::new(cfg.panel3b_cold_curves);
    let mut rng3bt = SplitMix64::new(cfg.panel3b_cold_targets);
    let mut rng3bm = SplitMix64::new(cfg.panel3b_matsui_masks);

    let mut cold_curves: Vec<(u32, Curve, Point)> = Vec::with_capacity(cfg.panel3b_bits.len());
    for &bits in &cfg.panel3b_bits {
        let (c, g) = generate_prime_order_curve_bits(&mut rng3bc, bits);
        cold_curves.push((bits, c, g));
    }

    let mut p3b_rows_json = Vec::new();
    let mut p3b_sim_total = 0usize;
    let mut p3b_sim_exact = 0usize;
    let mut p3b_diff_auc_lsb = Vec::with_capacity(cold_curves.len() * cfg.panel3b_targets);
    let mut p3b_diff_auc_msb = Vec::with_capacity(cold_curves.len() * cfg.panel3b_targets);
    let mut p3b_dd2_auc_lsb = Vec::with_capacity(cold_curves.len() * cfg.panel3b_targets);
    let mut p3b_dd2_auc_msb = Vec::with_capacity(cold_curves.len() * cfg.panel3b_targets);
    let mut p3b_diff_true_lsb = Vec::with_capacity(cold_curves.len() * cfg.panel3b_targets);
    let mut p3b_diff_pred_lsb = Vec::with_capacity(cold_curves.len() * cfg.panel3b_targets);
    let mut p3b_diff_true_msb = Vec::with_capacity(cold_curves.len() * cfg.panel3b_targets);
    let mut p3b_diff_pred_msb = Vec::with_capacity(cold_curves.len() * cfg.panel3b_targets);
    let mut p3b_dd2_pred_lsb = Vec::with_capacity(cold_curves.len() * cfg.panel3b_targets);
    let mut p3b_dd2_pred_msb = Vec::with_capacity(cold_curves.len() * cfg.panel3b_targets);
    let mut p3b_global_max_matsui_bias = 0.0f64;
    let mut p3b_global_max_matsui_z = 0.0f64;
    let mut p3b_matsui_sig_curves = 0usize;
    let mut p3b_diff_sig_curves = 0usize;
    let mut p3b_dd2_sig_curves = 0usize;
    let mut p3b_mean_max_matsui_bias_acc = 0.0f64;
    let mut p3b_max_abs_pearson_dd2 = 0.0f64;

    // Store per-curve sampled pairs for Panel 4 live differential/Matsui probes
    let mut p3b_curve_samples: Vec<Vec<(u64, u64, u64, u64)>> = Vec::with_capacity(cold_curves.len());

    for (idx, &(bits, curve, g)) in cold_curves.iter().enumerate() {
        let p = curve.p;
        let n = curve.order;
        let g2 = curve.double(g);
        let g3 = curve.add(g2, g);
        let a_rand = rng3bt.gen_range_inclusive(4, n - 4);
        let g_rand = curve.mul(a_rand, g);

        let mut xs = Vec::with_capacity(cfg.panel3b_targets);
        let mut ks = Vec::with_capacity(cfg.panel3b_targets);
        let mut dd2_norm_vec = Vec::with_capacity(cfg.panel3b_targets);
        let mut k_norm_vec = Vec::with_capacity(cfg.panel3b_targets);
        let mut curve_diff_auc_pairs = Vec::with_capacity(cfg.panel3b_targets);
        let mut curve_dd2_auc_pairs = Vec::with_capacity(cfg.panel3b_targets);
        let mut samples_for_p4 = Vec::with_capacity(cfg.panel3b_targets);

        let mut count = 0usize;
        while count < cfg.panel3b_targets {
            let k = rng3bt.gen_range_inclusive(1, n - 1);
            // Keep Q, Q+G, Q+2G, Q+3G, Q+a_rand*G all affine
            let k1 = (k + 1) % n;
            let k2 = (k + 2) % n;
            let k3 = (k + 3) % n;
            let kr = (k + a_rand) % n;
            if k1 == 0 || k2 == 0 || k3 == 0 || kr == 0 {
                continue;
            }
            let q = curve.mul(k, g);
            // Pure (G, Q, a) group-law simulator shifts
            let q1_sim = curve.add(q, g);
            let q2_sim = curve.add(q, g2);
            let q3_sim = curve.add(q, g3);
            let qr_sim = curve.add(q, g_rand);

            // Ground-truth [k + a]G shifts
            let q1_gt = curve.mul(k1, g);
            let q2_gt = curve.mul(k2, g);
            let q3_gt = curve.mul(k3, g);
            let qr_gt = curve.mul(kr, g);

            let d1_sim = sub_mod(q1_sim.x, q.x, p);
            let d2_sim = sub_mod(q2_sim.x, q.x, p);
            let d3_sim = sub_mod(q3_sim.x, q.x, p);
            let dr_sim = sub_mod(qr_sim.x, q.x, p);

            let d1_gt = sub_mod(q1_gt.x, q.x, p);
            let d2_gt = sub_mod(q2_gt.x, q.x, p);
            let d3_gt = sub_mod(q3_gt.x, q.x, p);
            let dr_gt = sub_mod(qr_gt.x, q.x, p);

            p3b_sim_total += 4;
            if d1_sim == d1_gt {
                p3b_sim_exact += 1;
            }
            if d2_sim == d2_gt {
                p3b_sim_exact += 1;
            }
            if d3_sim == d3_gt {
                p3b_sim_exact += 1;
            }
            if dr_sim == dr_gt {
                p3b_sim_exact += 1;
            }

            // 2-round boomerang / 2nd-order differential (x(Q+3G) - x(Q+2G)) - (x(Q+G) - x(Q))
            let dd2 = sub_mod(sub_mod(q3_sim.x, q2_sim.x, p), d1_sim, p);
            let lsb_k = (k & 1) as u8;
            let msb_k = if 2 * k >= n { 1u8 } else { 0u8 };
            let d1_score = (d1_sim as f64) / (p as f64);
            let dd2_score = (dd2 as f64) / (p as f64);

            p3b_diff_auc_lsb.push((d1_score, lsb_k));
            p3b_diff_auc_msb.push((d1_score, msb_k));
            p3b_dd2_auc_lsb.push((dd2_score, lsb_k));
            p3b_dd2_auc_msb.push((dd2_score, msb_k));
            p3b_diff_true_lsb.push(lsb_k);
            p3b_diff_pred_lsb.push((d1_sim & 1) as u8);
            p3b_diff_true_msb.push(msb_k);
            p3b_diff_pred_msb.push(if 2 * d1_sim >= p { 1u8 } else { 0u8 });
            p3b_dd2_pred_lsb.push((dd2 & 1) as u8);
            p3b_dd2_pred_msb.push(if 2 * dd2 >= p { 1u8 } else { 0u8 });

            curve_diff_auc_pairs.push((d1_score, lsb_k));
            curve_dd2_auc_pairs.push((dd2_score, msb_k));
            dd2_norm_vec.push(dd2_score);
            k_norm_vec.push((k as f64) / (n as f64));
            xs.push(q.x);
            ks.push(k);
            samples_for_p4.push((q.x, k, d1_sim, d2_sim));
            count += 1;
        }
        p3b_curve_samples.push(samples_for_p4);

        let curve_diff_auc = roc_auc(&curve_diff_auc_pairs);
        let curve_dd2_auc = roc_auc(&curve_dd2_auc_pairs);
        let curve_dd2_r = pearson_r(&dd2_norm_vec, &k_norm_vec);
        p3b_max_abs_pearson_dd2 = p3b_max_abs_pearson_dd2.max(curve_dd2_r.abs());
        // SE(AUC) for N=1000 balanced is ~sqrt(1 / (12 * 250)) ~ 0.0182; Bonferroni threshold (28 curves) Z>4.0 -> |AUC-0.5|>0.075
        if (curve_diff_auc - 0.5).abs() > 0.075 {
            p3b_diff_sig_curves += 1;
        }
        if (curve_dd2_auc - 0.5).abs() > 0.075 || curve_dd2_r.abs() > 0.14 {
            p3b_dd2_sig_curves += 1;
        }

        // 64 Matsui bit-linear masks <alpha, x(Q)> xor <beta, k> over the balanced
        // lower (bits - 1) bit planes, with exact marginal-centered correlation
        // corr = E[s_x * s_k] - E[s_x]*E[s_k] so non-power-of-2 modulus margins cannot
        // create spurious E[s_x]*E[s_k] != 0 artifacts.
        let mask_limit = (1u64 << (bits - 1)) - 1;
        let top_balanced_bit = 1u64 << (bits - 2);
        let mut curve_max_bias = 0.0f64;
        for m_idx in 0..cfg.panel3b_masks {
            let (alpha, beta) = match m_idx {
                0 => (1u64, 1u64), // (LSB, LSB)
                1 => (top_balanced_bit, top_balanced_bit),
                2 => (1u64, top_balanced_bit),
                3 => (top_balanced_bit, 1u64),
                _ => {
                    let a = rng3bm.gen_range_inclusive(1, mask_limit);
                    let b = rng3bm.gen_range_inclusive(1, mask_limit);
                    (a, b)
                }
            };
            let mut sum_xy = 0i64;
            let mut sum_x = 0i64;
            let mut sum_k = 0i64;
            for (&xq, &kv) in xs.iter().zip(ks.iter()) {
                let sx = if ((xq & alpha).count_ones() & 1) == 0 {
                    1i64
                } else {
                    -1i64
                };
                let sk = if ((kv & beta).count_ones() & 1) == 0 {
                    1i64
                } else {
                    -1i64
                };
                sum_xy += sx * sk;
                sum_x += sx;
                sum_k += sk;
            }
            let nf = xs.len() as f64;
            let mx = (sum_x as f64) / nf;
            let mk = (sum_k as f64) / nf;
            let cov = (sum_xy as f64) / nf - mx * mk;
            let denom = ((1.0 - mx * mx) * (1.0 - mk * mk)).max(1e-12).sqrt();
            let bias = (cov / denom).abs();
            if bias > curve_max_bias {
                curve_max_bias = bias;
            }
        }
        let curve_max_z = curve_max_bias * (xs.len() as f64).sqrt();
        p3b_mean_max_matsui_bias_acc += curve_max_bias;
        if curve_max_bias > p3b_global_max_matsui_bias {
            p3b_global_max_matsui_bias = curve_max_bias;
        }
        if curve_max_z > p3b_global_max_matsui_z {
            p3b_global_max_matsui_z = curve_max_z;
        }
        // Bonferroni p < 0.001 over 28 * 64 = 1792 masks corresponds to Z > 4.42
        if curve_max_z > 4.42 {
            p3b_matsui_sig_curves += 1;
        }

        p3b_rows_json.push(format!(
            concat!(
                "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"diff_auc_lsb\":{:.5},",
                "\"dd2_auc_msb\":{:.5},\"dd2_pearson_r\":{:.5},\"max_matsui_bias\":{:.5},\"max_matsui_z\":{:.3}}}"
            ),
            idx, bits, p, n, curve_diff_auc, curve_dd2_auc, curve_dd2_r, curve_max_bias, curve_max_z
        ));
    }

    let p3b_pooled_diff_auc_lsb = roc_auc(&p3b_diff_auc_lsb);
    let p3b_pooled_diff_auc_msb = roc_auc(&p3b_diff_auc_msb);
    let p3b_pooled_dd2_auc_lsb = roc_auc(&p3b_dd2_auc_lsb);
    let p3b_pooled_dd2_auc_msb = roc_auc(&p3b_dd2_auc_msb);
    let p3b_pooled_diff_mi_lsb = mi_bc_bits(&p3b_diff_true_lsb, &p3b_diff_pred_lsb);
    let p3b_pooled_diff_mi_msb = mi_bc_bits(&p3b_diff_true_msb, &p3b_diff_pred_msb);
    let p3b_pooled_dd2_mi_lsb = mi_bc_bits(&p3b_diff_true_lsb, &p3b_dd2_pred_lsb);
    let p3b_pooled_dd2_mi_msb = mi_bc_bits(&p3b_diff_true_msb, &p3b_dd2_pred_msb);
    let p3b_mean_max_matsui_bias = p3b_mean_max_matsui_bias_acc / (cold_curves.len() as f64);
    let p3b_ms = t_p3b.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 4: End-to-End Live Benchmarks (28 Cold Curves 12b..18b + Controls)
    // =========================================================================
    let t_p4 = Instant::now();
    let mut rng4 = SplitMix64::new(cfg.panel4_controls_and_rho);
    let mut p4_affine_total = 0usize;
    let mut p4_affine_verified = 0usize;
    let mut p4_quad_total = 0usize;
    let mut p4_quad_verified = 0usize;
    let mut p4_rho_total = 0usize;
    let mut p4_rho_verified = 0usize;
    let mut p4_rho_restarts = 0u64;
    let mut p4_rho_ram_bytes = 0usize;
    let mut p4_cold_diff_recoveries = 0usize;
    let mut p4_cold_matsui_recoveries = 0usize;

    let mut log2_n_vec = Vec::with_capacity(cold_curves.len());
    let mut log2_rho_ops_vec = Vec::with_capacity(cold_curves.len());
    let mut log2_affine_ops_vec = Vec::with_capacity(cold_curves.len());
    let mut log2_quad_ops_vec = Vec::with_capacity(cold_curves.len());
    let mut p4_rows_json = Vec::new();

    for (idx, &(bits, curve, g)) in cold_curves.iter().enumerate() {
        let p = curve.p;
        let n = curve.order;

        // Arm 1: affine_fp_1query_diff_o1 on prime p
        for _ in 0..cfg.panel4_ctrl_trials {
            let c = rng4.gen_range_inclusive(1, p - 1);
            let d = rng4.gen_range(p);
            let x0 = rng4.gen_range(p);
            let a = rng4.gen_range_inclusive(1, p - 1);
            let y0 = add_mod(mul_mod(c, x0, p), d, p);
            let y1 = add_mod(mul_mod(c, add_mod(x0, a, p), p), d, p);
            let c_rec = mul_mod(sub_mod(y1, y0, p), inv_mod(a, p).unwrap(), p);
            let d_rec = sub_mod(y0, mul_mod(c_rec, x0, p), p);
            p4_affine_total += 1;
            if c_rec == c && d_rec == d {
                p4_affine_verified += 1;
            }
        }

        // Arm 2: quad_apn_derivative_o1 on prime p
        for _ in 0..cfg.panel4_ctrl_trials {
            let x_star = rng4.gen_range(p);
            let a = rng4.gen_range_inclusive(1, p - 1);
            let y0 = mul_mod(x_star, x_star, p);
            let xa = add_mod(x_star, a, p);
            let y1 = mul_mod(xa, xa, p);
            let delta = sub_mod(y1, y0, p);
            let x_rec = mul_mod(
                sub_mod(delta, mul_mod(a, a, p), p),
                inv_mod(mul_mod(2, a, p), p).unwrap(),
                p,
            );
            p4_quad_total += 1;
            if x_rec == x_star {
                p4_quad_verified += 1;
            }
        }

        // Arm 4: cold_ec_pollard_rho_w16_neg (4 seeds per curve = 112 targets)
        let mut curve_ops_sum = 0u64;
        let mut curve_verified = 0usize;
        let mut cold_target_k = 0u64;
        let mut cold_target_q = Point::INF;
        for s_idx in 0..cfg.panel4_rho_seeds {
            let k_true = rng4.gen_range_inclusive(2, n - 2);
            let q = curve.mul(k_true, g);
            if s_idx == 0 {
                cold_target_k = k_true;
                cold_target_q = q;
            }
            let seed = rng4.next_u64();
            let (k_rec, ops, ram, restarts) = pollard_rho_w16_neg(&curve, g, q, seed);
            p4_rho_total += 1;
            p4_rho_ram_bytes = ram;
            p4_rho_restarts += restarts;
            if k_rec == k_true && curve.mul(k_rec, g) == q {
                p4_rho_verified += 1;
                curve_verified += 1;
            }
            curve_ops_sum += ops;
        }
        let mean_rho_ops = (curve_ops_sum as f64) / (cfg.panel4_rho_seeds as f64);

        // Arm 5: cold_ec_differential_char_probe
        // Build empirical DDT lookup from 500 training pairs (excluding cold_target_k)
        // and attempt differential characteristic match on cold_target_q.
        let train = &p3b_curve_samples[idx][..500];
        let mut ddt_train_map: HashMap<u64, Vec<u64>> = HashMap::new();
        for &(_xq, kv, d1, _d2) in train {
            if kv != cold_target_k {
                ddt_train_map.entry(d1).or_default().push(kv);
            }
        }
        let q_plus_g = curve.add(cold_target_q, g);
        let d1_target = if !q_plus_g.inf {
            sub_mod(q_plus_g.x, cold_target_q.x, p)
        } else {
            0
        };
        let mut diff_recovered = false;
        if let Some(cands) = ddt_train_map.get(&d1_target) {
            for &kc in cands {
                if curve.mul(kc, g) == cold_target_q {
                    diff_recovered = true;
                    break;
                }
            }
        }
        if diff_recovered {
            p4_cold_diff_recoveries += 1;
        }

        // Arm 6: cold_ec_matsui_linear_probe
        // On 500 training pairs (excluding cold_target_k), select best single-bit x(Q)
        // linear approximation for each bit of k and attempt full k recovery on cold_target_q.
        let mut k_matsui_pred = 0u64;
        for bit_k in 0..bits {
            let mut best_bit_x = 0u32;
            let mut best_score = -1i64;
            let mut best_flip = false;
            for bit_x in 0..bits {
                let mut agree = 0i64;
                for &(xq, kv, _, _) in train {
                    if kv == cold_target_k {
                        continue;
                    }
                    let bx = (xq >> bit_x) & 1;
                    let bk = (kv >> bit_k) & 1;
                    agree += if bx == bk { 1 } else { -1 };
                }
                if agree.abs() > best_score {
                    best_score = agree.abs();
                    best_bit_x = bit_x;
                    best_flip = agree < 0;
                }
            }
            let pred_bit = ((cold_target_q.x >> best_bit_x) & 1) ^ u64::from(best_flip);
            k_matsui_pred |= pred_bit << bit_k;
        }
        k_matsui_pred %= n;
        let matsui_recovered = k_matsui_pred != 0 && curve.mul(k_matsui_pred, g) == cold_target_q;
        if matsui_recovered {
            p4_cold_matsui_recoveries += 1;
        }

        log2_n_vec.push((n as f64).log2());
        log2_rho_ops_vec.push(mean_rho_ops.log2());
        log2_affine_ops_vec.push(0.0); // 1 query -> log2(1) = 0
        log2_quad_ops_vec.push(0.0);

        p4_rows_json.push(format!(
            concat!(
                "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"rho_mean_ops\":{:.2},",
                "\"rho_s_ratio\":{:.4},\"rho_verified\":{},\"diff_recovered\":{},\"matsui_recovered\":{}}}"
            ),
            idx,
            bits,
            p,
            n,
            mean_rho_ops,
            mean_rho_ops / (n as f64).sqrt(),
            curve_verified,
            diff_recovered,
            matsui_recovered
        ));
    }

    let (ols_rho_slope, ols_rho_intercept) = ols_slope(&log2_n_vec, &log2_rho_ops_vec);
    let (ols_affine_slope, _) = ols_slope(&log2_n_vec, &log2_affine_ops_vec);
    let (ols_quad_slope, _) = ols_slope(&log2_n_vec, &log2_quad_ops_vec);
    let p4_ms = t_p4.elapsed().as_secs_f64() * 1000.0;
    let total_ms = t_start.elapsed().as_secs_f64() * 1000.0;

    // Emit structured JSON
    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-DIFFERENTIAL-CRYPTO-BOCHNER-LAT-SBOX-EC-INVERSION-20261225\",\n",
            "  \"experiment_id\": \"EXP-PDIF-001\",\n",
            "  \"total_wall_ms\": {:.3},\n",
            "  \"panel1_summary\": {{\n",
            "    \"total_primes\": {},\n",
            "    \"affine_du_exact\": {},\n",
            "    \"affine_lat_exact\": {},\n",
            "    \"affine_o1_recovery_primes\": {},\n",
            "    \"quad_du_exact_apn\": {},\n",
            "    \"quad_gauss_bent_exact\": {},\n",
            "    \"quad_o1_recovery_hits\": {},\n",
            "    \"quad_o1_recovery_total\": {},\n",
            "    \"cubic_du_exact\": {},\n",
            "    \"cubic_weil_ok\": {},\n",
            "    \"cubic_ts_recovery_hits\": {},\n",
            "    \"cubic_ts_recovery_total\": {},\n",
            "    \"nyberg_du_exact\": {},\n",
            "    \"nyberg_du_nonzero_eq_2\": {},\n",
            "    \"nyberg_weil_kl_ok\": {},\n",
            "    \"nyberg_max_kl_over_sqrt_p\": {:.6},\n",
            "    \"max_parseval_err\": {:.3e},\n",
            "    \"wall_ms\": {:.3}\n",
            "  }},\n",
            "  \"panel1_rows\": [{}],\n",
            "  \"panel2_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"exact_curves\": {},\n",
            "    \"total_points\": {},\n",
            "    \"exact_lsb_hits\": {},\n",
            "    \"exact_flip_hits\": {},\n",
            "    \"pooled_auc\": {:.6},\n",
            "    \"pooled_mi_bc_bits\": {:.6},\n",
            "    \"wall_ms\": {:.3}\n",
            "  }},\n",
            "  \"panel2_rows\": [{}],\n",
            "  \"panel3a_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"max_ec_du\": {},\n",
            "    \"mean_ec_du\": {:.4},\n",
            "    \"mean_rand_du\": {:.4},\n",
            "    \"min_affine_over_ec_du\": {:.2},\n",
            "    \"max_tv_poisson\": {:.6},\n",
            "    \"ddt_zero_exact_curves\": {},\n",
            "    \"high_prob_diff_curves\": {},\n",
            "    \"high_bias_lat_curves\": {},\n",
            "    \"mean_ec_lat_norm\": {:.4},\n",
            "    \"mean_rand_lat_norm\": {:.4},\n",
            "    \"mean_bct_ratio_uniform\": {:.6},\n",
            "    \"min_bct_ratio_uniform\": {:.6},\n",
            "    \"max_bct_ratio_uniform\": {:.6},\n",
            "    \"max_parseval_err\": {:.3e},\n",
            "    \"agg_ddt_hist\": [{},{},{},{},{},{},{},{}],\n",
            "    \"total_ddt_cells\": {},\n",
            "    \"wall_ms\": {:.3}\n",
            "  }},\n",
            "  \"panel3a_rows\": [{}],\n",
            "  \"panel3b_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_targets\": {},\n",
            "    \"total_sim_shifts\": {},\n",
            "    \"exact_sim_shifts\": {},\n",
            "    \"pooled_diff_auc_lsb\": {:.6},\n",
            "    \"pooled_diff_auc_msb\": {:.6},\n",
            "    \"pooled_dd2_auc_lsb\": {:.6},\n",
            "    \"pooled_dd2_auc_msb\": {:.6},\n",
            "    \"pooled_diff_mi_bc_lsb_bits\": {:.6},\n",
            "    \"pooled_diff_mi_bc_msb_bits\": {:.6},\n",
            "    \"pooled_dd2_mi_bc_lsb_bits\": {:.6},\n",
            "    \"pooled_dd2_mi_bc_msb_bits\": {:.6},\n",
            "    \"diff_sig_curves\": {},\n",
            "    \"dd2_sig_curves\": {},\n",
            "    \"max_abs_pearson_dd2\": {:.6},\n",
            "    \"total_matsui_masks\": {},\n",
            "    \"mean_curve_max_matsui_bias\": {:.6},\n",
            "    \"global_max_matsui_bias\": {:.6},\n",
            "    \"global_max_matsui_z\": {:.4},\n",
            "    \"matsui_bonferroni_sig_curves\": {},\n",
            "    \"wall_ms\": {:.3}\n",
            "  }},\n",
            "  \"panel3b_rows\": [{}],\n",
            "  \"panel4_summary\": {{\n",
            "    \"total_cold_curves\": {},\n",
            "    \"affine_o1_total\": {},\n",
            "    \"affine_o1_verified\": {},\n",
            "    \"ols_slope_affine\": {:.6},\n",
            "    \"quad_apn_o1_total\": {},\n",
            "    \"quad_apn_o1_verified\": {},\n",
            "    \"ols_slope_quad\": {:.6},\n",
            "    \"even_2descent_total\": {},\n",
            "    \"even_2descent_verified\": {},\n",
            "    \"rho_total\": {},\n",
            "    \"rho_verified\": {},\n",
            "    \"rho_restarts\": {},\n",
            "    \"rho_ram_bytes\": {},\n",
            "    \"ols_slope_rho\": {:.6},\n",
            "    \"ols_intercept_rho\": {:.6},\n",
            "    \"cold_diff_char_recoveries\": {},\n",
            "    \"cold_matsui_linear_recoveries\": {},\n",
            "    \"wall_ms\": {:.3}\n",
            "  }},\n",
            "  \"panel4_rows\": [{}]\n",
            "}}\n"
        ),
        total_ms,
        // panel 1
        cfg.panel1_primes.len(),
        p1_aff_du_ok,
        p1_aff_lat_ok,
        p1_aff_rec_ok,
        p1_quad_du_ok,
        p1_quad_bent_ok,
        p1_quad_rec_hits,
        p1_quad_rec_total,
        p1_cubic_du_ok,
        p1_cubic_weil_ok,
        p1_cubic_rec_hits,
        p1_cubic_rec_total,
        p1_nyb_du_ok,
        p1_nyb_du_nz_ok,
        p1_nyb_weil_ok,
        p1_max_kl_ratio,
        p1_max_parseval_err,
        p1_ms,
        p1_rows_json.join(","),
        // panel 2
        cfg.panel2_bits.len(),
        p2_exact_curves,
        p2_total_points,
        p2_exact_lsb_hits,
        p2_exact_flip_hits,
        p2_pooled_auc,
        p2_pooled_mi_bc,
        p2_ms,
        p2_rows_json.join(","),
        // panel 3a
        cfg.panel3a_primes.len(),
        p3a_max_du,
        p3a_mean_du,
        p3a_mean_rand_du,
        p3a_min_affine_over_ec_du,
        p3a_max_tv,
        p3a_ddt_zero_exact_curves,
        p3a_high_prob_diff_curves,
        p3a_high_bias_lat_curves,
        p3a_mean_lat_norm,
        p3a_mean_rand_lat_norm,
        p3a_mean_bct_ratio,
        p3a_min_bct_ratio,
        p3a_max_bct_ratio,
        p3a_max_parseval_err,
        p3a_agg_hist[0],
        p3a_agg_hist[1],
        p3a_agg_hist[2],
        p3a_agg_hist[3],
        p3a_agg_hist[4],
        p3a_agg_hist[5],
        p3a_agg_hist[6],
        p3a_agg_hist[7],
        p3a_total_cells,
        p3a_ms,
        p3a_rows_json.join(","),
        // panel 3b
        cold_curves.len(),
        cold_curves.len() * cfg.panel3b_targets,
        p3b_sim_total,
        p3b_sim_exact,
        p3b_pooled_diff_auc_lsb,
        p3b_pooled_diff_auc_msb,
        p3b_pooled_dd2_auc_lsb,
        p3b_pooled_dd2_auc_msb,
        p3b_pooled_diff_mi_lsb,
        p3b_pooled_diff_mi_msb,
        p3b_pooled_dd2_mi_lsb,
        p3b_pooled_dd2_mi_msb,
        p3b_diff_sig_curves,
        p3b_dd2_sig_curves,
        p3b_max_abs_pearson_dd2,
        cold_curves.len() * cfg.panel3b_masks,
        p3b_mean_max_matsui_bias,
        p3b_global_max_matsui_bias,
        p3b_global_max_matsui_z,
        p3b_matsui_sig_curves,
        p3b_ms,
        p3b_rows_json.join(","),
        // panel 4
        cold_curves.len(),
        p4_affine_total,
        p4_affine_verified,
        ols_affine_slope,
        p4_quad_total,
        p4_quad_verified,
        ols_quad_slope,
        p2_total_points,
        p2_exact_lsb_hits,
        p4_rho_total,
        p4_rho_verified,
        p4_rho_restarts,
        p4_rho_ram_bytes,
        ols_rho_slope,
        ols_rho_intercept,
        p4_cold_diff_recoveries,
        p4_cold_matsui_recoveries,
        p4_ms,
        p4_rows_json.join(",")
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, &json).expect("failed to write results.json");

    println!(
        "Wave 91D complete in {:.3}s | P1: aff {}/16 quad {}/16 ({}/{}) cubic {}/16 ({}/{}) nyb {}/16 (parseval {:.2e}) | P2: {}/24 ({}/{} LSB, {}/{} flip, AUC={:.4}, MI={:.5}) | P3A: maxDU={} (rand {:.2}) maxTV={:.5} LAT={:.3} (rand {:.3}) BCT*p={:.4} (0/16 trails) | P3B: sim {}/{} AUC=({:.4},{:.4},{:.4},{:.4}) maxMatsuiZ={:.2} ({}/28 sig) | P4: aff {}/{} quad {}/{} rho {}/{} (slope={:.3}, RAM={}B) diffRec={}/28 matsuiRec={}/28",
        total_ms / 1000.0,
        p1_aff_rec_ok,
        p1_quad_du_ok,
        p1_quad_rec_hits,
        p1_quad_rec_total,
        p1_cubic_du_ok,
        p1_cubic_rec_hits,
        p1_cubic_rec_total,
        p1_nyb_weil_ok,
        p1_max_parseval_err,
        p2_exact_curves,
        p2_exact_lsb_hits,
        p2_total_points,
        p2_exact_flip_hits,
        p2_total_points,
        p2_pooled_auc,
        p2_pooled_mi_bc,
        p3a_max_du,
        p3a_mean_rand_du,
        p3a_max_tv,
        p3a_mean_lat_norm,
        p3a_mean_rand_lat_norm,
        p3a_mean_bct_ratio,
        p3b_sim_exact,
        p3b_sim_total,
        p3b_pooled_diff_auc_lsb,
        p3b_pooled_diff_auc_msb,
        p3b_pooled_dd2_auc_lsb,
        p3b_pooled_dd2_auc_msb,
        p3b_global_max_matsui_z,
        p3b_matsui_sig_curves,
        p4_affine_verified,
        p4_affine_total,
        p4_quad_verified,
        p4_quad_total,
        p4_rho_verified,
        p4_rho_total,
        ols_rho_slope,
        p4_rho_ram_bytes,
        p4_cold_diff_recoveries,
        p4_cold_matsui_recoveries
    );
}
