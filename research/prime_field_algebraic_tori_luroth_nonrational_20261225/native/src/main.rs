#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_tori_luroth::*;

struct SeedConfig {
    s_p1_primes: u64,
    s_p1_cayley: u64,
    s_p1_targets: u64,
    s_p1_rho: u64,
    s_p2_primes: u64,
    s_p2_ceilidh: u64,
    s_p2_xtr: u64,
    s_p3a_curves: u64,
    s_p3b_curves: u64,
    s_p3b_targets: u64,
    s_p4_ec_targets: u64,
    s_p4_ec_rho: u64,
    p1_bits: Vec<u32>,
    p1_cayley_pts: usize,
    p1_lucas_len: usize,
    p1_lucas_bm_len: usize,
    p1_rho_seeds: usize,
    p1_extra_rels: usize,
    p2_bits: Vec<u32>,
    p2_xtr_powers: usize,
    p2_xtr_bm_len: usize,
    p2_ceilidh_pts: usize,
    p3a_ranges: Vec<(u64, u64)>,
    p3b_bits: Vec<u32>,
    p3b_pts_per_curve: usize,
    p4_ec_rho_seeds: usize,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let idx = text.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &text[idx + pat.len()..];
    let colon = after.find(':').unwrap();
    let num_str: String = after[colon + 1..]
        .chars()
        .skip_while(|c| c.is_whitespace())
        .take_while(|c| c.is_ascii_digit())
        .collect();
    num_str.parse::<u64>().unwrap()
}

fn extract_u32_array(text: &str, key: &str) -> Vec<u32> {
    let pat = format!("\"{key}\"");
    let idx = text.find(&pat).unwrap_or_else(|| panic!("missing array {key}"));
    let after = &text[idx + pat.len()..];
    let lb = after.find('[').unwrap();
    let rb = after[lb..].find(']').unwrap();
    after[lb + 1..lb + rb]
        .split(',')
        .filter_map(|s| s.trim().parse::<u32>().ok())
        .collect()
}

fn extract_pair_array(text: &str, key: &str) -> Vec<(u64, u64)> {
    let pat = format!("\"{key}\"");
    let idx = text.find(&pat).unwrap_or_else(|| panic!("missing pair array {key}"));
    let after = &text[idx + pat.len()..];
    let mut out = Vec::new();
    let mut depth = 0i32;
    let mut cur = String::new();
    let mut started = false;
    for ch in after.chars() {
        if ch == '[' {
            depth += 1;
            started = true;
            if depth == 2 {
                cur.clear();
            }
        } else if ch == ']' {
            if depth == 2 {
                let parts: Vec<u64> = cur
                    .split(',')
                    .filter_map(|s| s.trim().parse::<u64>().ok())
                    .collect();
                if parts.len() == 2 {
                    out.push((parts[0], parts[1]));
                }
            }
            depth -= 1;
            if started && depth == 0 {
                break;
            }
        } else if depth == 2 {
            cur.push(ch);
        }
    }
    out
}

fn load_seeds(path: &str) -> SeedConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    SeedConfig {
        s_p1_primes: extract_u64(&text, "panel1_t2_primes"),
        s_p1_cayley: extract_u64(&text, "panel1_t2_cayley_pts"),
        s_p1_targets: extract_u64(&text, "panel1_t2_targets"),
        s_p1_rho: extract_u64(&text, "panel1_t2_rho_walks"),
        s_p2_primes: extract_u64(&text, "panel2_t6_primes"),
        s_p2_ceilidh: extract_u64(&text, "panel2_t6_ceilidh_pts"),
        s_p2_xtr: extract_u64(&text, "panel2_t6_xtr_gens"),
        s_p3a_curves: extract_u64(&text, "panel3a_small_ec_curves"),
        s_p3b_curves: extract_u64(&text, "panel3b_cold_ec_curves"),
        s_p3b_targets: extract_u64(&text, "panel3b_cold_targets"),
        s_p4_ec_targets: extract_u64(&text, "panel4_ec_rho_targets"),
        s_p4_ec_rho: extract_u64(&text, "panel4_ec_rho_walks"),
        p1_bits: extract_u32_array(&text, "panel1_t2_prime_bits"),
        p1_cayley_pts: extract_u64(&text, "cayley_points_per_prime") as usize,
        p1_lucas_len: extract_u64(&text, "lucas_sequence_len") as usize,
        p1_lucas_bm_len: extract_u64(&text, "lucas_bm_len") as usize,
        p1_rho_seeds: extract_u64(&text, "rho_seeds_per_prime") as usize,
        p1_extra_rels: extract_u64(&text, "ic_extra_relations") as usize,
        p2_bits: extract_u32_array(&text, "panel2_t6_prime_bits"),
        p2_xtr_powers: extract_u64(&text, "xtr_powers_per_prime") as usize,
        p2_xtr_bm_len: extract_u64(&text, "xtr_bm_len") as usize,
        p2_ceilidh_pts: extract_u64(&text, "ceilidh_points_per_prime") as usize,
        p3a_ranges: extract_pair_array(&text, "panel3a_ec_order_ranges"),
        p3b_bits: extract_u32_array(&text, "panel3b_cold_ec_bits"),
        p3b_pts_per_curve: extract_u64(&text, "points_per_curve") as usize,
        p4_ec_rho_seeds: extract_u64(&text, "ec_rho_seeds_per_curve") as usize,
    }
}

fn ols_json(f: &OlsFit) -> String {
    format!(
        "{{\"n\": {}, \"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}}}",
        f.n, f.slope, f.intercept, f.r2, f.ci95_low, f.ci95_high
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--seeds" && i + 1 < args.len() {
            seeds_path = args[i + 1].clone();
            i += 2;
        } else if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }
    assert!(!seeds_path.is_empty(), "pass --seeds <SEEDS.json>");
    assert!(!out_path.is_empty(), "pass --out <results.json>");

    let wall_start = Instant::now();
    let cfg = load_seeds(&seeds_path);

    // ========================================================================
    // PANEL 1: Positive Control A — T_2(F_p) Cayley, Lucas LC=2, Live Z[i] IC vs Rho
    // ========================================================================
    let mut rng_p1 = SplitMix64::new(cfg.s_p1_primes);
    let mut rng_p1_cay = SplitMix64::new(cfg.s_p1_cayley);
    let mut rng_p1_tgt = SplitMix64::new(cfg.s_p1_targets);
    let mut rng_p1_rho = SplitMix64::new(cfg.s_p1_rho);

    let mut used_p1 = Vec::new();
    let mut p1_rows_json = Vec::new();

    let mut p1_cayley_total = 0u64;
    let mut p1_cayley_verified = 0u64;
    let mut p1_lucas_checks = 0u64;
    let mut p1_lucas_verified = 0u64;
    let mut p1_lc2_exact = 0usize;
    let mut p1_ic_verified = 0usize;
    let mut p1_rho_total = 0usize;
    let mut p1_rho_verified = 0usize;

    let mut p1_ns = Vec::new();
    let mut p1_ic_ops_vec = Vec::new();
    let mut p1_ic_cells_vec = Vec::new();
    let mut p1_rho_steps_vec = Vec::new();
    let mut p1_rho_fmul_vec = Vec::new();

    // Also calibrate T_2 quadratic parity positive control (20,000 points)
    let mut t2_ctrl_chi = Vec::with_capacity(20_000);
    let mut t2_ctrl_lbl = Vec::with_capacity(20_000);

    for (idx, &bits) in cfg.p1_bits.iter().enumerate() {
        let (p, n) = sample_t2_safe_prime(bits, &mut rng_p1, &used_p1);
        used_p1.push(p);

        // 1A. Cayley bijection verification (100 pts/prime -> 2,000 total)
        let mut cay_ok = 0u64;
        for _ in 0..cfg.p1_cayley_pts {
            let t = rng_p1_cay.gen_range(p);
            let elem = t2_cayley(t, p);
            if elem.norm(p) == 1 && t2_cayley_inv(elem, p) == Some(t) {
                cay_ok += 1;
            }
        }
        p1_cayley_total += cfg.p1_cayley_pts as u64;
        p1_cayley_verified += cay_ok;

        // Calibrate T_2 full-group quadratic parity character on 1,000 points/prime
        // Pick a generator of the full T_2(F_p) group of even order p+1
        let mut full_gen = T2Elem::ONE;
        for _ in 0..200 {
            let t = 1 + rng_p1_cay.gen_range(p - 1);
            let cand = t2_cayley(t, p);
            if cand.pow(p.div_ceil(2), p) != T2Elem::ONE {
                full_gen = cand;
                break;
            }
        }
        let mut cur_fg = full_gen;
        for k_par in 1..=1000u64 {
            let chi = usize::from(legendre(mod_add(cur_fg.a, 1, p), p) == 1);
            t2_ctrl_chi.push(chi);
            t2_ctrl_lbl.push((k_par & 1) as u8);
            cur_fg = cur_fg.mul(full_gen, p);
        }

        // 1B. Lucas 2-term trace recurrence + F_p Berlekamp-Massey LC == 2
        let g = find_t2_subgroup_gen(p, n, &mut rng_p1);
        let mut traces = Vec::with_capacity(cfg.p1_lucas_len);
        let mut cur = T2Elem::ONE;
        for _ in 0..cfg.p1_lucas_len {
            traces.push(cur.trace(p));
            cur = cur.mul(g, p);
        }
        let t1 = traces[1];
        let mut luc_ok = 0u64;
        let luc_tot = (cfg.p1_lucas_len - 2) as u64;
        for j in 1..(cfg.p1_lucas_len - 1) {
            let rhs = mod_sub(mod_mul(t1, traces[j], p), traces[j - 1], p);
            if traces[j + 1] == rhs {
                luc_ok += 1;
            }
        }
        p1_lucas_checks += luc_tot;
        p1_lucas_verified += luc_ok;

        let (lc_t2, _) = berlekamp_massey_fp(&traces[..cfg.p1_lucas_bm_len], p);
        if lc_t2 == 2 {
            p1_lc2_exact += 1;
        }

        // 1C. Live Z[i] smooth-norm IC vs matched W=16 <-1>-Pollard rho
        let k_secret = 2 + rng_p1_tgt.gen_range(n - 3);
        let h = g.pow(k_secret, p);
        let ic = t2_zi_index_calculus(p, n, 4, g, h, cfg.p1_extra_rels);
        if ic.verified && ic.k_rec == k_secret {
            p1_ic_verified += 1;
        }

        let mut rho_steps_sum = 0u64;
        let mut rho_fmul_sum = 0u64;
        let mut rho_wall_sum = 0.0f64;
        let mut rho_ok_here = 0usize;
        for _ in 0..cfg.p1_rho_seeds {
            let rseed = rng_p1_rho.next_u64();
            let k_r = 2 + rng_p1_rho.gen_range(n - 3);
            let h_r = g.pow(k_r, p);
            let rr = t2_pollard_rho_w16_neg(p, n, g, h_r, rseed);
            p1_rho_total += 1;
            if rr.verified && rr.k_rec == k_r {
                p1_rho_verified += 1;
                rho_ok_here += 1;
            }
            rho_steps_sum += rr.steps;
            rho_fmul_sum += rr.fmul_equiv;
            rho_wall_sum += rr.wall_ms;
        }
        let rho_mean_steps = (rho_steps_sum as f64) / (cfg.p1_rho_seeds as f64);
        let rho_mean_fmul = (rho_fmul_sum as f64) / (cfg.p1_rho_seeds as f64);
        let rho_mean_wall = rho_wall_sum / (cfg.p1_rho_seeds as f64);

        p1_ns.push(n as f64);
        p1_ic_ops_vec.push(ic.total_ops.max(1) as f64);
        p1_ic_cells_vec.push((ic.sieve_cells + ic.descent_cells).max(1) as f64);
        p1_rho_steps_vec.push(rho_mean_steps.max(1.0));
        p1_rho_fmul_vec.push(rho_mean_fmul.max(1.0));

        p1_rows_json.push(format!(
            concat!(
                "      {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, ",
                "\"cayley_ok\": {}, \"lucas_ok\": {}, \"lc_fp\": {}, ",
                "\"ic_verified\": {}, \"ic_fb_bound\": {}, \"ic_fb_size\": {}, ",
                "\"ic_rels\": {}, \"ic_cells\": {}, \"ic_total_ops\": {}, \"ic_wall_ms\": {:.4}, ",
                "\"rho_ok\": {}, \"rho_mean_steps\": {:.2}, \"rho_mean_fmul\": {:.2}, \"rho_wall_ms\": {:.4}}}"
            ),
            idx,
            bits,
            p,
            n,
            cay_ok,
            luc_ok,
            lc_t2,
            ic.verified && ic.k_rec == k_secret,
            ic.fb_bound,
            ic.fb_size,
            ic.relations_found,
            ic.sieve_cells + ic.descent_cells,
            ic.total_ops,
            ic.wall_ms,
            rho_ok_here,
            rho_mean_steps,
            rho_mean_fmul,
            rho_mean_wall
        ));
    }

    let p1_ic_ops_ols = ols_log2(&p1_ns, &p1_ic_ops_vec);
    let p1_ic_cells_ols = ols_log2(&p1_ns, &p1_ic_cells_vec);
    let p1_rho_steps_ols = ols_log2(&p1_ns, &p1_rho_steps_vec);
    let p1_rho_fmul_ols = ols_log2(&p1_ns, &p1_rho_fmul_vec);
    let (t2_ctrl_mi_raw, t2_ctrl_mi_bc) = mutual_info_bc(&t2_ctrl_chi, &t2_ctrl_lbl, 2);

    // ========================================================================
    // PANEL 2: Positive Control B — T_6(F_p) XTR LC=3 & CEILIDH 3x Compression
    // ========================================================================
    let mut rng_p2 = SplitMix64::new(cfg.s_p2_primes);
    let mut rng_p2_ceil = SplitMix64::new(cfg.s_p2_ceilidh);
    let mut rng_p2_xtr = SplitMix64::new(cfg.s_p2_xtr);

    let mut used_p2 = Vec::new();
    let mut p2_rows_json = Vec::new();
    let mut p2_xtr_checks = 0u64;
    let mut p2_xtr_verified = 0u64;
    let mut p2_lc3_exact = 0usize;
    let mut p2_ceilidh_total = 0u64;
    let mut p2_ceilidh_verified = 0u64;

    for (idx, &bits) in cfg.p2_bits.iter().enumerate() {
        let p = sample_t6_prime(bits, &mut rng_p2, &used_p2);
        used_p2.push(p);
        let ctx = find_irreducible_cubic(p);
        let order_t6 = p * p - p + 1;

        // 2A. CEILIDH birational compression (100 pts/prime -> 1,600 total)
        let mut ceil_ok = 0u64;
        let mut tries = 0u64;
        while ceil_ok < cfg.p2_ceilidh_pts as u64 && tries < 20_000 {
            tries += 1;
            let u = 1 + rng_p2_ceil.gen_range(p - 1);
            let v = 1 + rng_p2_ceil.gen_range(p - 1);
            if let Some(gamma) = ceilidh_decompress(u, v, ctx) {
                let ord_ok = gamma.pow(order_t6, ctx) == Fp6::ONE;
                let n3_ok = gamma.norm_to_fp3(ctx) == Fp6::ONE;
                let n2_ok = gamma.norm_to_fp2(ctx) == Fp6::ONE;
                let inv_ok = ceilidh_compress(gamma, ctx) == Some((u, v));
                if ord_ok && n3_ok && n2_ok && inv_ok {
                    ceil_ok += 1;
                }
            }
        }
        p2_ceilidh_total += cfg.p2_ceilidh_pts as u64;
        p2_ceilidh_verified += ceil_ok;

        // 2B. XTR 3-term linear trace recurrence in F_{p^2} + F_{p^2} BM LC == 3
        let g = find_t6_xtr_gen(ctx, &mut rng_p2_xtr);
        let mut traces = Vec::with_capacity(cfg.p2_xtr_powers);
        let mut cur = Fp6::ONE;
        for _ in 0..cfg.p2_xtr_powers {
            traces.push(cur.xtr_trace(ctx));
            cur = cur.mul(g, ctx);
        }
        let c1 = traces[1];
        let c1_p = c1.frob(p);
        let mut xtr_ok = 0u64;
        let xtr_tot = (cfg.p2_xtr_powers - 3) as u64;
        for j in 0..(cfg.p2_xtr_powers - 3) {
            let rhs = c1
                .mul(traces[j + 2], p, 3)
                .sub(c1_p.mul(traces[j + 1], p, 3), p)
                .add(traces[j], p);
            if traces[j + 3] == rhs {
                xtr_ok += 1;
            }
        }
        p2_xtr_checks += xtr_tot;
        p2_xtr_verified += xtr_ok;

        let (lc_t6, _) = berlekamp_massey_fp2(&traces[..cfg.p2_xtr_bm_len], p, 3);
        if lc_t6 == 3 {
            p2_lc3_exact += 1;
        }

        p2_rows_json.push(format!(
            concat!(
                "      {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order_t6\": {}, ",
                "\"cubic_r\": {}, \"cubic_s\": {}, \"ceilidh_ok\": {}, ",
                "\"xtr_ok\": {}, \"xtr_total\": {}, \"lc_fp2\": {}}}"
            ),
            idx, bits, p, order_t6, ctx.r, ctx.s, ceil_ok, xtr_ok, xtr_tot, lc_t6
        ));
    }

    // ========================================================================
    // PANEL 3A: Exhaustive Full-Period F_p Berlekamp-Massey on 16 E(F_p) Curves (9..11b)
    // ========================================================================
    let mut rng_p3a = SplitMix64::new(cfg.s_p3a_curves);
    let mut used_n3a = Vec::new();
    let mut p3a_rows_json = Vec::new();
    let mut p3a_ns = Vec::new();
    let mut p3a_lcs = Vec::new();
    let mut p3a_in_band = 0usize;
    let mut p3a_min_ratio = f64::INFINITY;
    let mut p3a_max_ratio = f64::NEG_INFINITY;

    for (idx, &(n_lo, n_hi)) in cfg.p3a_ranges.iter().enumerate() {
        let (curve, g) = sample_small_ec_curve(n_lo, n_hi, &mut rng_p3a, &used_n3a);
        used_n3a.push(curve.n);
        let mut xs = Vec::with_capacity((curve.n - 1) as usize);
        let mut cur = g;
        for _ in 1..curve.n {
            if let EcPoint::Aff(x, _) = cur {
                xs.push(x);
            }
            cur = curve.add(cur, g);
        }
        let (lc, _) = berlekamp_massey_fp(&xs, curve.p);
        let ratio = (lc as f64) / (curve.n as f64);
        if (0.49..=0.51).contains(&ratio) {
            p3a_in_band += 1;
        }
        if ratio < p3a_min_ratio {
            p3a_min_ratio = ratio;
        }
        if ratio > p3a_max_ratio {
            p3a_max_ratio = ratio;
        }
        p3a_ns.push(curve.n as f64);
        p3a_lcs.push(lc as f64);
        p3a_rows_json.push(format!(
            "      {{\"idx\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"lc_fp\": {}, \"lc_over_n\": {:.6}}}",
            idx, curve.p, curve.a, curve.b, curve.n, lc, ratio
        ));
    }
    let p3a_lc_ols = ols_log2(&p3a_ns, &p3a_lcs);

    // ========================================================================
    // PANEL 3B & PANEL 4: 28 Cold Prime-Order E(F_p) Curves (12b..18b, 28,000 pts)
    // ========================================================================
    let mut rng_p3b_c = SplitMix64::new(cfg.s_p3b_curves);
    let mut rng_p3b_t = SplitMix64::new(cfg.s_p3b_targets);
    let mut rng_p4_tgt = SplitMix64::new(cfg.s_p4_ec_targets);
    let mut rng_p4_rho = SplitMix64::new(cfg.s_p4_ec_rho);

    let mut used_p3b = Vec::new();
    let mut cold_curves = Vec::with_capacity(cfg.p3b_bits.len());

    let mut rec_hits_by_d = [0u64; 4]; // d = 2, 3, 4, 8
    let mut rec_tested_by_d = [0u64; 4];
    let mut rec_curves_obeying = [0usize; 4];
    let mut rec_expected_random = [0.0f64; 4];
    let rec_orders = [2usize, 3, 4, 8];

    let mut pooled_auc_pairs: Vec<(f64, u8)> =
        Vec::with_capacity(cfg.p3b_bits.len() * cfg.p3b_pts_per_curve);
    let mut pooled_chi_feats: Vec<usize> =
        Vec::with_capacity(cfg.p3b_bits.len() * cfg.p3b_pts_per_curve);
    let mut pooled_bin_feats: Vec<usize> =
        Vec::with_capacity(cfg.p3b_bits.len() * cfg.p3b_pts_per_curve);
    let mut pooled_labels: Vec<u8> =
        Vec::with_capacity(cfg.p3b_bits.len() * cfg.p3b_pts_per_curve);

    let mut p4_ec_rows_json = Vec::new();
    let mut p4_ec_ns = Vec::new();
    let mut p4_ec_rho_steps_vec = Vec::new();
    let mut p4_ec_rho_ops30_vec = Vec::new();
    let mut p4_ec_rho_total = 0usize;
    let mut p4_ec_rho_verified = 0usize;
    let mut p4_ec_rho_max_bytes = 0usize;
    let mut p4_xtr_recoveries = 0usize;
    let mut p4_cayley_recoveries = 0usize;
    let mut p4_cayley_t2_solves_verified = 0usize;

    for (idx, &bits) in cfg.p3b_bits.iter().enumerate() {
        let (curve, g) = sample_cold_ec_curve(bits, &mut rng_p3b_c, &used_p3b);
        used_p3b.push(curve.p);
        cold_curves.push((curve, g));

        // 3B-1: Low-order linear recurrence tests (d in {2, 3, 4, 8}) on 1,000 consecutive multiples
        let k0 = 2 + rng_p3b_t.gen_range(curve.n - 3);
        let mut seq = Vec::with_capacity(cfg.p3b_pts_per_curve);
        let mut cur = curve.mul(g, k0);
        for _ in 0..cfg.p3b_pts_per_curve {
            if let EcPoint::Aff(x, _) = cur {
                seq.push(x);
            } else {
                seq.push(0);
            }
            cur = curve.add(cur, g);
        }
        for (di, &d) in rec_orders.iter().enumerate() {
            let (hits, tested, _) = test_order_d_recurrence(&seq, d, curve.p);
            rec_hits_by_d[di] += hits;
            rec_tested_by_d[di] += tested;
            rec_expected_random[di] += (tested as f64) / (curve.p as f64);
            if tested > 0 && hits * 20 >= tested {
                rec_curves_obeying[di] += 1;
            }
        }

        // 3B-2: Cayley rational-embedding leakage on 1,000 cold scalar-blind targets
        for _ in 0..cfg.p3b_pts_per_curve {
            let k_m = 2 + rng_p3b_t.gen_range(curve.n - 3);
            let q_m = curve.mul(g, k_m);
            if let EcPoint::Aff(xq, _) = q_m {
                let gam = t2_cayley(xq, curve.p);
                let tr_norm = (gam.trace(curve.p) as f64) / (curve.p as f64);
                let lbl = (k_m & 1) as u8;
                let chi = usize::from(legendre(mod_add(gam.a, 1, curve.p), curve.p) == 1);
                let bin = ((tr_norm * 8.0) as usize).min(7);
                pooled_auc_pairs.push((tr_norm, lbl));
                pooled_chi_feats.push(chi);
                pooled_bin_feats.push(bin);
                pooled_labels.push(lbl);
            }
        }

        // Panel 4: Live Cold EC Benchmarks (W=16 <-1>-Pollard rho x 4 seeds + XTR probe + Cayley transfer probe)
        let mut rho_steps_sum = 0u64;
        let mut rho_ops30_sum = 0u64;
        let mut rho_wall_sum = 0.0f64;
        let mut rho_ok_here = 0usize;
        for _ in 0..cfg.p4_ec_rho_seeds {
            let k_s = 2 + rng_p4_tgt.gen_range(curve.n - 3);
            let q_s = curve.mul(g, k_s);
            let rseed = rng_p4_rho.next_u64();
            let rr = ec_pollard_rho_w16_neg(curve, g, q_s, rseed);
            p4_ec_rho_total += 1;
            if rr.verified && rr.k_rec == k_s {
                p4_ec_rho_verified += 1;
                rho_ok_here += 1;
            }
            if rr.peak_bytes > p4_ec_rho_max_bytes {
                p4_ec_rho_max_bytes = rr.peak_bytes;
            }
            rho_steps_sum += rr.steps;
            rho_ops30_sum += rr.fmul_equiv;
            rho_wall_sum += rr.wall_ms;
        }
        let rho_mean_steps = (rho_steps_sum as f64) / (cfg.p4_ec_rho_seeds as f64);
        let rho_mean_ops30 = (rho_ops30_sum as f64) / (cfg.p4_ec_rho_seeds as f64);
        let rho_mean_wall = rho_wall_sum / (cfg.p4_ec_rho_seeds as f64);

        let k_probe = 2 + rng_p4_tgt.gen_range(curve.n - 3);
        let q_probe = curve.mul(g, k_probe);
        let (xtr_ok, xtr_ops) = ec_xtr_recurrence_probe(curve, g, q_probe);
        if xtr_ok {
            p4_xtr_recoveries += 1;
        }
        let (cay_ok, cay_t2_ok, cay_ops) = ec_t2_cayley_transfer_probe(curve, g, q_probe);
        if cay_ok {
            p4_cayley_recoveries += 1;
        }
        if cay_t2_ok {
            p4_cayley_t2_solves_verified += 1;
        }

        p4_ec_ns.push(curve.n as f64);
        p4_ec_rho_steps_vec.push(rho_mean_steps.max(1.0));
        p4_ec_rho_ops30_vec.push(rho_mean_ops30.max(1.0));

        p4_ec_rows_json.push(format!(
            concat!(
                "      {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, ",
                "\"rho_ok\": {}, \"rho_mean_steps\": {:.2}, \"rho_mean_ops30\": {:.2}, \"rho_wall_ms\": {:.4}, ",
                "\"xtr_probe_recovered\": {}, \"xtr_probe_ops\": {}, ",
                "\"cayley_transfer_recovered\": {}, \"cayley_t2_solved\": {}, \"cayley_transfer_ops\": {}}}"
            ),
            idx,
            bits,
            curve.p,
            curve.n,
            rho_ok_here,
            rho_mean_steps,
            rho_mean_ops30,
            rho_mean_wall,
            xtr_ok,
            xtr_ops,
            cay_ok,
            cay_t2_ok,
            cay_ops
        ));
    }

    let p3b_auc = roc_auc(&pooled_auc_pairs);
    let (p3b_mi_chi_raw, p3b_mi_chi_bc) = mutual_info_bc(&pooled_chi_feats, &pooled_labels, 2);
    let (p3b_mi_bin_raw, p3b_mi_bin_bc) = mutual_info_bc(&pooled_bin_feats, &pooled_labels, 8);
    let p4_ec_rho_steps_ols = ols_log2(&p4_ec_ns, &p4_ec_rho_steps_vec);
    let p4_ec_rho_ops30_ols = ols_log2(&p4_ec_ns, &p4_ec_rho_ops30_vec);

    let total_wall_s = wall_start.elapsed().as_secs_f64();

    // ========================================================================
    // Emit Complete Deterministic JSON Results
    // ========================================================================
    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-ALGEBRAIC-TORI-T2-T6-LUROTH-NONRATIONAL-EC-20261225\",\n",
            "  \"expspec_id\": \"EXP-PXT6-001\",\n",
            "  \"wall_s\": {:.4},\n",
            "  \"panel1_summary\": {{\n",
            "    \"total_primes\": {},\n",
            "    \"cayley_total\": {},\n",
            "    \"cayley_verified\": {},\n",
            "    \"lucas_checks\": {},\n",
            "    \"lucas_verified\": {},\n",
            "    \"lc2_exact_primes\": {},\n",
            "    \"t2_ic_verified\": {},\n",
            "    \"t2_rho_total\": {},\n",
            "    \"t2_rho_verified\": {},\n",
            "    \"t2_parity_ctrl_mi_raw\": {:.6},\n",
            "    \"t2_parity_ctrl_mi_bc\": {:.6},\n",
            "    \"t2_ic_ops_ols\": {},\n",
            "    \"t2_ic_cells_ols\": {},\n",
            "    \"t2_rho_steps_ols\": {},\n",
            "    \"t2_rho_fmul_ols\": {}\n",
            "  }},\n",
            "  \"panel2_summary\": {{\n",
            "    \"total_primes\": {},\n",
            "    \"xtr_checks\": {},\n",
            "    \"xtr_verified\": {},\n",
            "    \"lc3_exact_primes\": {},\n",
            "    \"ceilidh_total\": {},\n",
            "    \"ceilidh_verified\": {},\n",
            "    \"compression_ratio\": 3.0\n",
            "  }},\n",
            "  \"panel3a_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"in_band_049_051\": {},\n",
            "    \"min_lc_over_n\": {:.6},\n",
            "    \"max_lc_over_n\": {:.6},\n",
            "    \"lc_vs_n_ols\": {}\n",
            "  }},\n",
            "  \"panel3b_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_points\": {},\n",
            "    \"recurrence_d2_curves\": {},\n",
            "    \"recurrence_d3_curves\": {},\n",
            "    \"recurrence_d4_curves\": {},\n",
            "    \"recurrence_d8_curves\": {},\n",
            "    \"recurrence_hits\": [{}, {}, {}, {}],\n",
            "    \"recurrence_tested\": [{}, {}, {}, {}],\n",
            "    \"recurrence_expected_random\": [{:.4}, {:.4}, {:.4}, {:.4}],\n",
            "    \"cayley_trace_auc\": {:.6},\n",
            "    \"cayley_chi_mi_raw\": {:.6},\n",
            "    \"cayley_chi_mi_bc\": {:.6},\n",
            "    \"cayley_bin8_mi_raw\": {:.6},\n",
            "    \"cayley_bin8_mi_bc\": {:.6}\n",
            "  }},\n",
            "  \"panel4_summary\": {{\n",
            "    \"t2_ic_verified\": {},\n",
            "    \"t2_ic_ops_slope\": {:.6},\n",
            "    \"t2_ic_cells_slope\": {:.6},\n",
            "    \"t2_rho_verified\": {},\n",
            "    \"t2_rho_steps_slope\": {:.6},\n",
            "    \"cold_ec_curves\": {},\n",
            "    \"cold_ec_rho_total\": {},\n",
            "    \"cold_ec_rho_verified\": {},\n",
            "    \"cold_ec_rho_max_bytes\": {},\n",
            "    \"cold_ec_rho_steps_ols\": {},\n",
            "    \"cold_ec_rho_ops30_ols\": {},\n",
            "    \"ec_xtr_probe_recoveries\": {},\n",
            "    \"ec_t2_cayley_transfer_recoveries\": {},\n",
            "    \"ec_t2_cayley_t2_subproblem_verified\": {}\n",
            "  }},\n",
            "  \"panel1_rows\": [\n{}\n  ],\n",
            "  \"panel2_rows\": [\n{}\n  ],\n",
            "  \"panel3a_rows\": [\n{}\n  ],\n",
            "  \"panel4_ec_rows\": [\n{}\n  ]\n",
            "}}\n"
        ),
        total_wall_s,
        cfg.p1_bits.len(),
        p1_cayley_total,
        p1_cayley_verified,
        p1_lucas_checks,
        p1_lucas_verified,
        p1_lc2_exact,
        p1_ic_verified,
        p1_rho_total,
        p1_rho_verified,
        t2_ctrl_mi_raw,
        t2_ctrl_mi_bc,
        ols_json(&p1_ic_ops_ols),
        ols_json(&p1_ic_cells_ols),
        ols_json(&p1_rho_steps_ols),
        ols_json(&p1_rho_fmul_ols),
        cfg.p2_bits.len(),
        p2_xtr_checks,
        p2_xtr_verified,
        p2_lc3_exact,
        p2_ceilidh_total,
        p2_ceilidh_verified,
        cfg.p3a_ranges.len(),
        p3a_in_band,
        p3a_min_ratio,
        p3a_max_ratio,
        ols_json(&p3a_lc_ols),
        cfg.p3b_bits.len(),
        pooled_labels.len(),
        rec_curves_obeying[0],
        rec_curves_obeying[1],
        rec_curves_obeying[2],
        rec_curves_obeying[3],
        rec_hits_by_d[0],
        rec_hits_by_d[1],
        rec_hits_by_d[2],
        rec_hits_by_d[3],
        rec_tested_by_d[0],
        rec_tested_by_d[1],
        rec_tested_by_d[2],
        rec_tested_by_d[3],
        rec_expected_random[0],
        rec_expected_random[1],
        rec_expected_random[2],
        rec_expected_random[3],
        p3b_auc,
        p3b_mi_chi_raw,
        p3b_mi_chi_bc,
        p3b_mi_bin_raw,
        p3b_mi_bin_bc,
        p1_ic_verified,
        p1_ic_ops_ols.slope,
        p1_ic_cells_ols.slope,
        p1_rho_verified,
        p1_rho_steps_ols.slope,
        cfg.p3b_bits.len(),
        p4_ec_rho_total,
        p4_ec_rho_verified,
        p4_ec_rho_max_bytes,
        ols_json(&p4_ec_rho_steps_ols),
        ols_json(&p4_ec_rho_ops30_ols),
        p4_xtr_recoveries,
        p4_cayley_recoveries,
        p4_cayley_t2_solves_verified,
        p1_rows_json.join(",\n"),
        p2_rows_json.join(",\n"),
        p3a_rows_json.join(",\n"),
        p4_ec_rows_json.join(",\n")
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output parent dir");
    }
    fs::write(&out_path, json).expect("write results.json");

    println!(
        "Wave 89B complete in {:.3}s | P1: Cayley {}/{}, Lucas {}/{}, LC=2 {}/{}, T2 IC {}/{} (ops OLS {:.4}, cells OLS {:.4}) vs T2 Rho {}/{} (OLS {:.4}) | P2: XTR {}/{}, LC=3 {}/{}, CEILIDH {}/{} | P3A: EC BM {}/{} in [0.49,0.51] (OLS {:.4}, R2 {:.6}) | P3B: rec d<=8 {}/{}/{}/{}, AUC {:.5}, MI_bc chi={:.6} bin8={:.6} | P4: EC Rho {}/{} (OLS {:.4}, {} B), XTR probe {}/28, Cayley transfer {}/28",
        total_wall_s,
        p1_cayley_verified, p1_cayley_total,
        p1_lucas_verified, p1_lucas_checks,
        p1_lc2_exact, cfg.p1_bits.len(),
        p1_ic_verified, cfg.p1_bits.len(),
        p1_ic_ops_ols.slope, p1_ic_cells_ols.slope,
        p1_rho_verified, p1_rho_total, p1_rho_steps_ols.slope,
        p2_xtr_verified, p2_xtr_checks,
        p2_lc3_exact, cfg.p2_bits.len(),
        p2_ceilidh_verified, p2_ceilidh_total,
        p3a_in_band, cfg.p3a_ranges.len(), p3a_lc_ols.slope, p3a_lc_ols.r2,
        rec_curves_obeying[0], rec_curves_obeying[1], rec_curves_obeying[2], rec_curves_obeying[3],
        p3b_auc, p3b_mi_chi_bc, p3b_mi_bin_bc,
        p4_ec_rho_verified, p4_ec_rho_total, p4_ec_rho_steps_ols.slope, p4_ec_rho_max_bytes,
        p4_xtr_recoveries, p4_cayley_recoveries
    );
}
