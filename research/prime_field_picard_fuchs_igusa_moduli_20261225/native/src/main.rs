#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_picard_fuchs_moduli::{
    Curve, Point, Rng, compute_channel_stats, count_legendre_all_lambdas,
    eval_hasse_igusa_and_deriv, exact_order_from_multiple, gcd_u64, hasse_igusa_poly, is_prime,
    lagrange_eval_mod_p, largest_prime_factor, legendre_j_invariant, legendre_symbol, mod_add,
    mod_mul, mod_sub, ols_slope, pearson_r_and_z, picard_fuchs_residual, solve_moduli_s3_ic,
    solve_mov_zi_ic, solve_pohlig_hellman, solve_pollard_rho_neg_w16,
};

// ============================================================================
// Minimal Zero-Dependency JSON Extraction for SEEDS.json
// ============================================================================

fn extract_u64(json: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let idx = json
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &json[idx + pat.len()..];
    let colon = rest.find(':').unwrap();
    let num_str: String = rest[colon + 1..]
        .chars()
        .skip_while(|c| c.is_whitespace())
        .take_while(|c| c.is_ascii_digit())
        .collect();
    num_str.parse::<u64>().unwrap()
}

fn extract_u64_array(json: &str, key: &str) -> Vec<u64> {
    let pat = format!("\"{key}\"");
    let idx = json
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &json[idx + pat.len()..];
    let open = rest.find('[').unwrap();
    let close = rest[open..].find(']').unwrap();
    let body = &rest[open + 1..open + close];
    body.split(',')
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

struct SeedConfig {
    panel1_primes: Vec<u64>,
    panel2_seed: u64,
    panel2_bits: Vec<u32>,
    panel2_curves_per_bit: usize,
    panel2_targets_per_curve: usize,
    panel2_smooth_delta_max: u64,
    panel2_smooth_lpf_max: u64,
    panel3_seed: u64,
    panel3_bits: Vec<u32>,
    panel3_curves_per_bit: usize,
    panel3_neighbors_per_curve: usize,
    panel3_targets_per_curve: usize,
    panel3_bench_curves_per_bit: usize,
    panel3_bench_targets_per_curve: usize,
}

fn parse_seeds(json: &str) -> SeedConfig {
    SeedConfig {
        panel1_primes: extract_u64_array(json, "panel1_hasse_igusa_primes"),
        panel2_seed: extract_u64(json, "panel2_weak_neighbor_seed"),
        panel2_bits: extract_u64_array(json, "panel2_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        panel2_curves_per_bit: extract_u64(json, "panel2_curves_per_bit") as usize,
        panel2_targets_per_curve: extract_u64(json, "panel2_targets_per_curve") as usize,
        panel2_smooth_delta_max: extract_u64(json, "panel2_smooth_delta_max"),
        panel2_smooth_lpf_max: extract_u64(json, "panel2_smooth_lpf_max"),
        panel3_seed: extract_u64(json, "panel3_cold_seed"),
        panel3_bits: extract_u64_array(json, "panel3_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        panel3_curves_per_bit: extract_u64(json, "panel3_curves_per_bit") as usize,
        panel3_neighbors_per_curve: extract_u64(json, "panel3_neighbors_per_curve") as usize,
        panel3_targets_per_curve: extract_u64(json, "panel3_targets_per_curve") as usize,
        panel3_bench_curves_per_bit: extract_u64(json, "panel3_bench_curves_per_bit") as usize,
        panel3_bench_targets_per_curve: extract_u64(json, "panel3_bench_targets_per_curve")
            as usize,
    }
}

// ============================================================================
// Helper Generators
// ============================================================================

fn pick_generator_order_r(curve: &Curve, r: u64, cofactor: u64, rng: &mut Rng) -> Point {
    loop {
        let pt = curve.random_point(rng);
        let g = curve.scalar_mul(pt, cofactor);
        if g != Point::Inf && curve.scalar_mul(g, r) == Point::Inf {
            return g;
        }
    }
}

fn pick_max_cyclic_generator(curve: &Curve, order: u64, rng: &mut Rng) -> (Point, u64) {
    // Legendre curves have full 2-torsion E[2] <= E(F_p), so max cyclic order is at least order/2
    // (or order/4 if E(F_p) has a Z/2 x Z/2 x ... with factor 2). Pick a point of maximal order >= order/2.
    let mut best_pt = Point::Inf;
    let mut best_ord = 0u64;
    for _ in 0..24 {
        let pt = curve.random_point(rng);
        let o = exact_order_from_multiple(curve, pt, order);
        if o > best_ord {
            best_ord = o;
            best_pt = pt;
            if best_ord >= order / 2 {
                return (best_pt, best_ord);
            }
        }
    }
    (best_pt, best_ord)
}

fn find_prime_p_3mod4_with_prime_r(r_bits: u32, start_offset: u64, used: &[u64]) -> u64 {
    // Choose prime subgroup order r of exact bit-length `r_bits`, so p = 4*r - 1 == 3 (mod 4).
    let lo_r = 1u64 << (r_bits - 1);
    let hi_r = (1u64 << r_bits) - 1;
    let mut r_cand = lo_r + (start_offset % (hi_r - lo_r - 4));
    if r_cand.is_multiple_of(2) {
        r_cand += 1;
    }
    loop {
        if r_cand >= hi_r {
            r_cand = lo_r + 1;
        }
        let p_cand = 4 * r_cand - 1;
        if is_prime(r_cand) && is_prime(p_cand) && !used.contains(&p_cand) {
            return p_cand;
        }
        r_cand += 2;
    }
}

fn find_prime_bits(bits: u32, start_offset: u64, used: &[u64]) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let mut cand = lo + (start_offset % (hi - lo - 8));
    if cand.is_multiple_of(2) {
        cand += 1;
    }
    loop {
        if cand >= hi {
            cand = lo + 1;
        }
        if !cand.is_multiple_of(3) && is_prime(cand) && !used.contains(&cand) {
            return cand;
        }
        cand += 2;
    }
}

// ============================================================================
// Main Runner
// ============================================================================

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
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
            other => panic!("unknown arg: {other}"),
        }
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let total_t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = parse_seeds(&seeds_text);

    // ========================================================================
    // PANEL 1: Live Positive Control A — Hasse-Igusa H_p, Picard-Fuchs ODE,
    //          Igusa Simple Roots, & Deuring-Igusa Trace Congruence
    // ========================================================================
    let mut p1_rows_json = Vec::new();
    let mut p1_ode_pass = 0usize;
    let mut p1_simple_roots_pass = 0usize;
    let mut p1_lambdas_total = 0u64;
    let mut p1_deuring_match = 0u64;
    let mut p1_ss_equiv_match = 0u64;
    let mut p1_ss_roots_total = 0u64;

    for &p in &cfg.panel1_primes {
        let hp = hasse_igusa_poly(p);
        let deg = hp.deg().unwrap_or(0);
        let pf_res = picard_fuchs_residual(&hp);
        let pf_zero = pf_res.is_zero();
        if pf_zero {
            p1_ode_pass += 1;
        }
        let g = hp.gcd(&hp.deriv());
        let simple_roots = g.coeffs == vec![1u64];
        if simple_roots {
            p1_simple_roots_pass += 1;
        }
        let sign = if ((p - 1) / 2).is_multiple_of(2) {
            1i64
        } else {
            -1i64
        };
        let counts = count_legendre_all_lambdas(p);
        let mut p_deuring_ok = 0u64;
        let mut p_ss_equiv_ok = 0u64;
        let mut p_ss_roots = 0u64;
        for (lam, _ord, trace) in &counts {
            let hp_val = hp.eval(*lam);
            let rhs = (sign * trace).rem_euclid(p as i64) as u64;
            if hp_val == rhs {
                p_deuring_ok += 1;
            }
            if (hp_val == 0) == (*trace == 0) {
                p_ss_equiv_ok += 1;
            }
            if hp_val == 0 {
                p_ss_roots += 1;
            }
        }
        p1_lambdas_total += counts.len() as u64;
        p1_deuring_match += p_deuring_ok;
        p1_ss_equiv_match += p_ss_equiv_ok;
        p1_ss_roots_total += p_ss_roots;

        p1_rows_json.push(format!(
            "    {{\"p\": {p}, \"deg_hp\": {deg}, \"picard_fuchs_zero\": {pf_zero}, \"gcd_hp_hp_prime_eq_1\": {simple_roots}, \"lambdas_checked\": {}, \"deuring_match\": {p_deuring_ok}, \"ss_equiv_match\": {p_ss_equiv_ok}, \"fp_ss_roots\": {p_ss_roots}}}",
            counts.len()
        ));
    }
    assert_eq!(p1_ode_pass, cfg.panel1_primes.len());
    assert_eq!(p1_simple_roots_pass, cfg.panel1_primes.len());
    assert_eq!(p1_deuring_match, p1_lambdas_total);
    assert_eq!(p1_ss_equiv_match, p1_lambdas_total);

    // ========================================================================
    // PANEL 2: Live Positive Control B — Easy-Moduli Neighbors (12b..20b)
    //          Supersingular H_p(-1)==0 k=2 MOV & Smooth-Neighbor E_{lam+delta} PH
    //          vs Matched Cold Legendre W=16 <-1>-Pollard Rho
    // ========================================================================
    let mut rng2 = Rng::new(cfg.panel2_seed);
    let mut used_p2 = Vec::new();
    let mut p2_rows_json = Vec::new();

    let mut mov_log_r = Vec::new();
    let mut mov_log_ops = Vec::new();
    let mut ph_log_ord = Vec::new();
    let mut ph_log_ops = Vec::new();
    let mut p2_rho_log_r = Vec::new();
    let mut p2_rho_log_ops = Vec::new();

    let mut p2_mov_verified = 0usize;
    let mut p2_ph_verified = 0usize;
    let mut p2_rho_verified = 0usize;
    let mut p2_hp_ss_zero_verified = 0usize;
    let mut p2_total_solves = 0usize;
    let mut p2_min_ph_speedup = f64::INFINITY;
    let mut p2_max_ph_speedup = 0.0f64;
    let mut p2_max_mov_speedup = 0.0f64;

    for &bits in &cfg.panel2_bits {
        for c_idx in 0..cfg.panel2_curves_per_bit {
            // Find prime p == 3 (mod 4) of bit-length `bits` with (p+1)/4 prime,
            // AND a cold Legendre curve E_{lam0} with a B-smooth neighbor E_{lam0+delta} (delta <= 32).
            let (p, r_ss, lam0, r_cold, delta_sm, ord_sm, lpf_sm) = loop {
                let offset = rng2.next_u64();
                let p_cand = find_prime_p_3mod4_with_prime_r(bits, offset, &used_p2);
                let r_ss_cand = (p_cand + 1) / 4;
                // Search for cold Legendre lam0 with cofactor-4 prime r_cold and smooth neighbor within delta <= 32
                let mut found_pair = None;
                let base_lam = 3 + rng2.gen_range(p_cand - 10);
                for probe in 0..64u64 {
                    let lam = 2 + ((base_lam + probe * 37) % (p_cand - 4));
                    if lam == p_cand - 1 || lam == 2 || lam == p_cand.div_ceil(2) {
                        continue;
                    }
                    let (c_cold, _) = Curve::from_legendre(p_cand, lam);
                    let ord_cold = c_cold.count_points();
                    if !ord_cold.is_multiple_of(4) || ord_cold == p_cand + 1 {
                        continue;
                    }
                    let r_c = ord_cold / 4;
                    if !is_prime(r_c) {
                        continue;
                    }
                    // Scan delta in 1..=smooth_delta_max and pick the smoothest neighbor <= lpf_max
                    let mut best_sm: Option<(u64, u64, u64)> = None;
                    for d in 1..=cfg.panel2_smooth_delta_max {
                        let lam_n = (lam + d) % p_cand;
                        if lam_n < 2 {
                            continue;
                        }
                        let (c_n, _) = Curve::from_legendre(p_cand, lam_n);
                        let ord_n = c_n.count_points();
                        let lpf = largest_prime_factor(ord_n);
                        if lpf <= cfg.panel2_smooth_lpf_max
                            && gcd_u64(r_c, ord_n) == 1
                            && best_sm.is_none_or(|(_, _, bl)| lpf < bl)
                        {
                            best_sm = Some((d, ord_n, lpf));
                        }
                    }
                    if let Some((d, ord_n, lpf)) = best_sm {
                        found_pair = Some((p_cand, r_ss_cand, lam, r_c, d, ord_n, lpf));
                        break;
                    }
                }
                if let Some(res) = found_pair {
                    used_p2.push(p_cand);
                    break res;
                }
            };

            // Explicitly verify H_p(p - 1) == 0 mod p (supersingular root!)
            let (hp_ss_val, _) = eval_hasse_igusa_and_deriv(p, p - 1);
            assert_eq!(hp_ss_val, 0, "H_p(-1) must vanish for p == 3 mod 4");
            p2_hp_ss_zero_verified += 1;

            let (c_ss, _) = Curve::from_legendre(p, p - 1);
            let (c_cold, _) = Curve::from_legendre(p, lam0);
            let lam_sm = (lam0 + delta_sm) % p;
            let (c_sm, _) = Curve::from_legendre(p, lam_sm);

            let g_ss = pick_generator_order_r(&c_ss, r_ss, 4, &mut rng2);
            let g_cold = pick_generator_order_r(&c_cold, r_cold, 4, &mut rng2);
            let (g_sm, ord_g_sm) = pick_max_cyclic_generator(&c_sm, ord_sm, &mut rng2);

            let mut sum_mov_ops = 0u64;
            let mut sum_ph_ops = 0u64;
            let mut sum_rho_ops = 0u64;
            let mut sum_mov_ms = 0.0f64;
            let mut sum_ph_ms = 0.0f64;
            let mut sum_rho_ms = 0.0f64;

            for t_idx in 0..cfg.panel2_targets_per_curve {
                p2_total_solves += 1;
                // Arm B1: Supersingular k=2 MOV Z[i] IC
                let k_ss = 1 + rng2.gen_range(r_ss - 1);
                let q_ss = c_ss.scalar_mul(g_ss, k_ss);
                let mov_res = solve_mov_zi_ic(&c_ss, g_ss, q_ss, r_ss, bits);
                assert!(mov_res.verified && mov_res.k_rec == k_ss);
                p2_mov_verified += 1;
                sum_mov_ops += mov_res.total_ops;
                sum_mov_ms += mov_res.wall_ms;
                mov_log_r.push((r_ss as f64).log2());
                mov_log_ops.push((mov_res.total_ops as f64).log2());

                // Arm B2: Smooth-neighbor Pohlig-Hellman
                let k_sm = 1 + rng2.gen_range(ord_g_sm - 1);
                let q_sm = c_sm.scalar_mul(g_sm, k_sm);
                let ph_res = solve_pohlig_hellman(&c_sm, g_sm, q_sm, ord_g_sm);
                assert!(ph_res.verified && ph_res.k_rec == k_sm);
                p2_ph_verified += 1;
                sum_ph_ops += ph_res.group_ops;
                sum_ph_ms += ph_res.wall_ms;
                ph_log_ord.push((ord_g_sm as f64).log2());
                ph_log_ops.push((ph_res.group_ops as f64).log2());

                // Matched cold Legendre W=16 <-1>-Pollard Rho
                let k_cold = 1 + rng2.gen_range(r_cold - 1);
                let q_cold = c_cold.scalar_mul(g_cold, k_cold);
                let rho_seed = cfg.panel2_seed ^ (p.wrapping_mul(1009)) ^ ((t_idx as u64) << 16);
                let rho_res = solve_pollard_rho_neg_w16(&c_cold, g_cold, q_cold, r_cold, rho_seed);
                assert!(rho_res.verified && rho_res.k_rec == k_cold);
                p2_rho_verified += 1;
                sum_rho_ops += rho_res.group_ops;
                sum_rho_ms += rho_res.wall_ms;
                p2_rho_log_r.push((r_cold as f64).log2());
                p2_rho_log_ops.push((rho_res.group_ops as f64).log2());
            }

            let t_cnt = cfg.panel2_targets_per_curve as f64;
            let mean_mov_ops = sum_mov_ops as f64 / t_cnt;
            let mean_ph_ops = sum_ph_ops as f64 / t_cnt;
            let mean_rho_ops = sum_rho_ops as f64 / t_cnt;
            let ph_speedup = mean_rho_ops / mean_ph_ops.max(1.0);
            let mov_speedup = mean_rho_ops / mean_mov_ops.max(1.0);
            if bits >= 16 {
                p2_min_ph_speedup = p2_min_ph_speedup.min(ph_speedup);
            }
            p2_max_ph_speedup = p2_max_ph_speedup.max(ph_speedup);
            p2_max_mov_speedup = p2_max_mov_speedup.max(mov_speedup);

            p2_rows_json.push(format!(
                "    {{\"bits\": {bits}, \"idx\": {c_idx}, \"p\": {p}, \"r_ss\": {r_ss}, \"hp_ss_val\": {hp_ss_val}, \"lam_cold\": {lam0}, \"r_cold\": {r_cold}, \"delta_smooth\": {delta_sm}, \"ord_smooth\": {ord_sm}, \"lpf_smooth\": {lpf_sm}, \"mean_mov_ops\": {mean_mov_ops:.2}, \"mean_ph_ops\": {mean_ph_ops:.2}, \"mean_cold_rho_ops\": {mean_rho_ops:.2}, \"mov_speedup_vs_rho\": {mov_speedup:.3}, \"ph_speedup_vs_rho\": {ph_speedup:.3}, \"mean_mov_ms\": {:.4}, \"mean_ph_ms\": {:.4}, \"mean_rho_ms\": {:.4}}}",
                sum_mov_ms / t_cnt,
                sum_ph_ms / t_cnt,
                sum_rho_ms / t_cnt
            ));
        }
    }

    let alpha_mov_p2 = ols_slope(&mov_log_r, &mov_log_ops);
    let alpha_ph_p2 = ols_slope(&ph_log_ord, &ph_log_ops);
    let alpha_rho_p2 = ols_slope(&p2_rho_log_r, &p2_rho_log_ops);

    // ========================================================================
    // PANEL 3: Core Cold Prime-Field E(F_p) Audit (12b..18b)
    //   32 Cold Legendre Curves + 32 Cold Cofactor-1 Short Weierstrass Curves
    //   (i) Cross-Curve Coprimality & Hom(G_0, E_delta) = {0} (1,024 + 1,024 pairs)
    //   (ii) Moduli-Deformation & Cross-Curve Lagrange Leakage (32,768 targets)
    //   (iii) End-to-End Live ECDLP Benchmarks (MOV vs PH vs W=16 <-1>-Rho vs m=2 S_3 IC)
    // ========================================================================
    let mut rng3 = Rng::new(cfg.panel3_seed);
    let mut used_p3 = Vec::new();

    // Coprimality counters
    let mut leg_pairs_total = 0usize;
    let mut leg_pairs_trace_distinct = 0usize;
    let mut leg_pairs_coprime = 0usize;
    let mut leg_pairs_weak_coprime_checked = 0usize;
    let mut leg_pairs_weak_coprime_ok = 0usize;

    let mut sw_pairs_total = 0usize;
    let mut sw_pairs_trace_distinct = 0usize;
    let mut sw_pairs_coprime = 0usize;
    let mut sw_pairs_weak_coprime_checked = 0usize;
    let mut sw_pairs_weak_coprime_ok = 0usize;

    // Leakage channel accumulators (16,384 Legendre + 16,384 SW targets)
    let mut ch_hp_scores = Vec::with_capacity(32 * cfg.panel3_targets_per_curve);
    let mut ch_j_scores = Vec::with_capacity(32 * cfg.panel3_targets_per_curve);
    let mut ch_lag_scores = Vec::with_capacity(32 * cfg.panel3_targets_per_curve);
    let mut ch_ss_scores = Vec::with_capacity(32 * cfg.panel3_targets_per_curve);
    let mut ch_leg_lsb = Vec::with_capacity(32 * cfg.panel3_targets_per_curve);
    let mut ch_leg_msb = Vec::with_capacity(32 * cfg.panel3_targets_per_curve);

    let mut ch_sw_lag_scores = Vec::with_capacity(32 * cfg.panel3_targets_per_curve);
    let mut ch_sw_lsb = Vec::with_capacity(32 * cfg.panel3_targets_per_curve);

    // Calibrated algebraic-section Lagrange positive control
    let mut ctrl_lag_total = 0usize;
    let mut ctrl_lag_exact_match = 0usize;
    let mut ctrl_lag_scores = Vec::new();
    let mut ctrl_lag_labels = Vec::new();

    // Curve-level SS distance vs cold Pollard rho S_rho correlation
    let mut curve_hp_norm_vec = Vec::new();
    let mut curve_s_rho_vec = Vec::new();

    // E2E benchmark accumulators (12b..18b)
    let mut e2e_rows_json = Vec::new();
    let mut e2e_leg_rho_log_r = Vec::new();
    let mut e2e_leg_rho_log_ops = Vec::new();
    let mut e2e_leg_ic_log_r = Vec::new();
    let mut e2e_leg_ic_log_ideal = Vec::new();
    let mut e2e_leg_ic_log_charged = Vec::new();

    let mut e2e_sw_rho_log_n = Vec::new();
    let mut e2e_sw_rho_log_ops = Vec::new();
    let mut e2e_sw_ic_log_n = Vec::new();
    let mut e2e_sw_ic_log_ideal = Vec::new();
    let mut e2e_sw_ic_log_charged = Vec::new();

    let mut e2e_leg_rho_verified = 0usize;
    let mut e2e_leg_ic_verified = 0usize;
    let mut e2e_sw_rho_verified = 0usize;
    let mut e2e_sw_ic_verified = 0usize;
    let mut e2e_leg_rho_wins_ideal = 0usize;
    let mut e2e_leg_rho_wins_charged = 0usize;
    let mut e2e_sw_rho_wins_ideal = 0usize;
    let mut e2e_sw_rho_wins_charged = 0usize;
    let mut e2e_total_s3_checks = 0usize;
    let mut e2e_total_rho_restarts = 0u64;

    for &bits in &cfg.panel3_bits {
        for c_idx in 0..cfg.panel3_curves_per_bit {
            let p = find_prime_bits(bits, rng3.next_u64(), &used_p3);
            used_p3.push(p);

            // ----------------------------------------------------------------
            // 1. Cold Legendre curve E_{lam0} with cleared prime-order subgroup r0 = #E / 4
            //    and 32 distinct-trace non-isogenous deformation neighbors (plus raw audit)
            // ----------------------------------------------------------------
            let (lam0, c_leg, ord_leg, r_leg) = loop {
                let lam = 2 + rng3.gen_range(p - 3);
                let (c, _) = Curve::from_legendre(p, lam);
                let ord = c.count_points();
                if ord.is_multiple_of(4) && ord != p + 1 && ord != p {
                    let r = ord / 4;
                    if is_prime(r) {
                        break (lam, c, ord, r);
                    }
                }
            };
            let trace_leg = (p as i64) + 1 - (ord_leg as i64);

            // Evaluate exact H_p(lam0), H_p'(lam0), j(E_{lam0}), and neighbor traces
            let (hp_val, hp_deriv) = eval_hasse_igusa_and_deriv(p, lam0);
            let j_leg = legendre_j_invariant(p, lam0);

            // Scan 32 non-isogenous deformation neighbors E_{lam0 + delta} (skipping singular {0, 1})
            let mut leg_neighbors: Vec<(u64, Curve, u64, Point)> = Vec::new();
            let mut d_step = 1u64;
            let mut collected = 0usize;
            while collected < cfg.panel3_neighbors_per_curve {
                let lam_n = (lam0 + d_step) % p;
                d_step += 1;
                if lam_n < 2 || lam_n == lam0 {
                    continue;
                }
                let (c_n, _) = Curve::from_legendre(p, lam_n);
                let ord_n = c_n.count_points();
                let trace_n = (p as i64) + 1 - (ord_n as i64);
                // Ensure we test genuine distinct-curve deformation neighbors (skip exact S_3 isomorphic copies of j)
                if legendre_j_invariant(p, lam_n) == j_leg {
                    continue;
                }
                // Check non-isogenous deformation condition: if accidental Sato-Tate trace equality occurs on a tiny prime,
                // we still verify whether it is non-weak; for our 32-neighbor non-isogenous audit we require trace_n != trace_leg
                // ONLY AFTER checking raw rate! Wait: let's check directly without skipping trace_n == trace_leg so our raw count is 100% unfiltered!
                leg_pairs_total += 1;
                if trace_n != trace_leg {
                    leg_pairs_trace_distinct += 1;
                }
                let g_coprime = gcd_u64(r_leg, ord_n) == 1;
                if g_coprime {
                    leg_pairs_coprime += 1;
                }
                // Check every weak (smooth lpf <= 101 or supersingular) neighbor
                if trace_n == 0 || largest_prime_factor(ord_n) <= 101 {
                    leg_pairs_weak_coprime_checked += 1;
                    if g_coprime {
                        leg_pairs_weak_coprime_ok += 1;
                    }
                }
                if leg_neighbors.len() < 4 && trace_n != trace_leg {
                    let (gn, _) = pick_max_cyclic_generator(&c_n, ord_n, &mut rng3);
                    leg_neighbors.push((lam_n, c_n, ord_n, gn));
                }
                collected += 1;
            }

            // Neighbor trace finite difference a_p(E_{lam0+1}) - a_p(E_{lam0})
            let lam_plus1 = if (lam0 + 1) % p < 2 { 2 } else { (lam0 + 1) % p };
            let (c_p1, _) = Curve::from_legendre(p, lam_plus1);
            let trace_p1 = ((p as i64) + 1 - (c_p1.count_points() as i64)).rem_euclid(p as i64) as u64;

            // ----------------------------------------------------------------
            // 2. Cold Cofactor-1 Prime-Order Short Weierstrass Curve E_{A, B}
            // ----------------------------------------------------------------
            let (sw_a, sw_b, c_sw, n_sw) = loop {
                let a = 1 + rng3.gen_range(p - 1);
                let b = 1 + rng3.gen_range(p - 1);
                let c = Curve::new(p, a, b);
                if !c.is_nonsingular() {
                    continue;
                }
                let ord = c.count_points();
                if ord != p + 1 && ord != p && is_prime(ord) {
                    break (a, b, c, ord);
                }
            };
            let trace_sw = (p as i64) + 1 - (n_sw as i64);

            // Scan 32 consecutive non-singular SW deformation neighbors E_{A, B + delta}
            let mut sw_neighbors: Vec<(u64, Curve, u64, Point)> = Vec::new();
            let mut b_step = 1u64;
            let mut sw_collected = 0usize;
            while sw_collected < cfg.panel3_neighbors_per_curve {
                let b_n = (sw_b + b_step) % p;
                b_step += 1;
                let c_n = Curve::new(p, sw_a, b_n);
                if !c_n.is_nonsingular() || b_n == sw_b {
                    continue;
                }
                let ord_n = c_n.count_points();
                let trace_n = (p as i64) + 1 - (ord_n as i64);
                sw_pairs_total += 1;
                if trace_n != trace_sw {
                    sw_pairs_trace_distinct += 1;
                }
                let g_coprime = gcd_u64(n_sw, ord_n) == 1;
                if g_coprime {
                    sw_pairs_coprime += 1;
                }
                if trace_n == 0 || largest_prime_factor(ord_n) <= 101 {
                    sw_pairs_weak_coprime_checked += 1;
                    if g_coprime {
                        sw_pairs_weak_coprime_ok += 1;
                    }
                }
                if sw_neighbors.len() < 4 && trace_n != trace_sw {
                    let (gn, _) = pick_max_cyclic_generator(&c_n, ord_n, &mut rng3);
                    sw_neighbors.push((b_n, c_n, ord_n, gn));
                }
                sw_collected += 1;
            }

            // ----------------------------------------------------------------
            // 3. Moduli-Deformation & Cross-Curve Lagrange Leakage Audit (512 targets / curve)
            // ----------------------------------------------------------------
            let g_leg = pick_generator_order_r(&c_leg, r_leg, 4, &mut rng3);
            let g_sw = pick_generator_order_r(&c_sw, n_sw, 1, &mut rng3);

            let leg_xs: Vec<u64> = leg_neighbors.iter().map(|x| x.0).collect();
            let sw_xs: Vec<u64> = sw_neighbors.iter().map(|x| x.0).collect();

            // Calibrated positive control: degree-3 algebraic section f(lam) = 2*lam^3 + 3*lam^2 + 5*lam + 7 mod p
            // (mirrors low-degree algebraic torsion/division-poly sections along the lambda-line)
            for _ in 0..8 {
                let c0 = rng3.gen_range(p);
                let c1 = rng3.gen_range(p);
                let c2 = rng3.gen_range(p);
                let c3 = rng3.gen_range(p);
                let eval_sec = |x: u64| -> u64 {
                    let x2 = mod_mul(x, x, p);
                    let x3 = mod_mul(x2, x, p);
                    mod_add(
                        mod_add(mod_mul(c3, x3, p), mod_mul(c2, x2, p), p),
                        mod_add(mod_mul(c1, x, p), c0, p),
                        p,
                    )
                };
                let ys: Vec<u64> = leg_xs.iter().map(|&lx| eval_sec(lx)).collect();
                let pred = lagrange_eval_mod_p(&leg_xs, &ys, lam0, p);
                let truth = eval_sec(lam0);
                ctrl_lag_total += 1;
                if pred == truth {
                    ctrl_lag_exact_match += 1;
                }
                let bit_truth = (truth & 1) as u8;
                ctrl_lag_scores.push(if (pred & 1) == 1 { 1.0 } else { 0.0 });
                ctrl_lag_labels.push(bit_truth);
            }

            let pf = p as f64;
            for _ in 0..cfg.panel3_targets_per_curve {
                // Cold Legendre target Q = [k]G
                let k = 1 + rng3.gen_range(r_leg - 1);
                let q_pt = c_leg.scalar_mul(g_leg, k);
                let Point::Affine(xq, _) = q_pt else {
                    continue;
                };
                let lsb = (k & 1) as u8;
                let msb = u8::from(k > r_leg / 2);

                // Channel 1: H_p(lam0) and H_p'(lam0) algebraic combination with x(Q)
                let h_comb = mod_add(mod_mul(xq, hp_val, p), hp_deriv, p);
                ch_hp_scores.push((h_comb as f64) / pf);

                // Channel 2: j(E_{lam0}) and neighbor trace a_p(E_{lam0+1}) combined with x(Q)
                let j_comb = mod_add(mod_mul(xq, j_leg, p), trace_p1, p);
                ch_j_scores.push((j_comb as f64) / pf);

                // Channel 3: Cross-curve lambda-Lagrange extrapolation of x([k]G_{lam+delta}) at lam0
                let mut lag_ys = [0u64; 4];
                for (ni, (_, cn, ord_n, gn)) in leg_neighbors.iter().enumerate() {
                    let pt_n = cn.scalar_mul(*gn, k % *ord_n);
                    lag_ys[ni] = match pt_n {
                        Point::Affine(xn, _) => xn,
                        Point::Inf => 0,
                    };
                }
                let x_pred = lagrange_eval_mod_p(&leg_xs, &lag_ys, lam0, p);
                let dist = mod_sub(xq, x_pred, p).min(mod_sub(x_pred, xq, p));
                ch_lag_scores.push((dist as f64) / (0.5 * pf));

                // Channel 4: H_p residue / Legendre symbol moduli probe
                let ss_mix = mod_add(
                    mod_mul(xq, mod_add(hp_val, 1, p), p),
                    (legendre_symbol(mod_add(xq, hp_val, p), p) + 1) as u64,
                    p,
                );
                ch_ss_scores.push((ss_mix as f64) / pf);

                ch_leg_lsb.push(lsb);
                ch_leg_msb.push(msb);

                // Cold SW target Q_sw = [k_sw]G_sw
                let k_sw = 1 + rng3.gen_range(n_sw - 1);
                let q_sw = c_sw.scalar_mul(g_sw, k_sw);
                let Point::Affine(xq_sw, _) = q_sw else {
                    continue;
                };
                let mut sw_ys = [0u64; 4];
                for (ni, (_, cn, ord_n, gn)) in sw_neighbors.iter().enumerate() {
                    let pt_n = cn.scalar_mul(*gn, k_sw % *ord_n);
                    sw_ys[ni] = match pt_n {
                        Point::Affine(xn, _) => xn,
                        Point::Inf => 0,
                    };
                }
                let x_sw_pred = lagrange_eval_mod_p(&sw_xs, &sw_ys, sw_b, p);
                let sw_dist = mod_sub(xq_sw, x_sw_pred, p).min(mod_sub(x_sw_pred, xq_sw, p));
                ch_sw_lag_scores.push((sw_dist as f64) / (0.5 * pf));
                ch_sw_lsb.push((k_sw & 1) as u8);
            }

            // Quick single rho solve on all 32 cold Legendre curves to measure |H_p(lam0)| vs S_rho
            let k_corr = 1 + rng3.gen_range(r_leg - 1);
            let q_corr = c_leg.scalar_mul(g_leg, k_corr);
            let rho_corr = solve_pollard_rho_neg_w16(
                &c_leg,
                g_leg,
                q_corr,
                r_leg,
                cfg.panel3_seed ^ p.wrapping_mul(31337) ^ (c_idx as u64),
            );
            assert!(rho_corr.verified && rho_corr.k_rec == k_corr);
            let hp_centered = (hp_val.min(p - hp_val) as f64) / (0.5 * pf);
            curve_hp_norm_vec.push(hp_centered);
            curve_s_rho_vec.push((rho_corr.group_ops as f64) / (r_leg as f64).sqrt());

            // ----------------------------------------------------------------
            // 4. End-to-End Live ECDLP Benchmarks (first 4 curves per bit-length)
            // ----------------------------------------------------------------
            if c_idx < cfg.panel3_bench_curves_per_bit {
                let mut leg_rho_ops_sum = 0u64;
                let mut leg_ic_ideal_sum = 0u64;
                let mut leg_ic_charged_sum = 0u64;
                let mut sw_rho_ops_sum = 0u64;
                let mut sw_ic_ideal_sum = 0u64;
                let mut sw_ic_charged_sum = 0u64;

                for t_idx in 0..cfg.panel3_bench_targets_per_curve {
                    // Cold Legendre E_{lam0}
                    let kl = 1 + rng3.gen_range(r_leg - 1);
                    let ql = c_leg.scalar_mul(g_leg, kl);
                    let seed_l = cfg.panel3_seed ^ p.wrapping_mul(131) ^ ((t_idx as u64) << 20);
                    let rho_l = solve_pollard_rho_neg_w16(&c_leg, g_leg, ql, r_leg, seed_l);
                    assert!(rho_l.verified && rho_l.k_rec == kl);
                    e2e_leg_rho_verified += 1;
                    e2e_total_rho_restarts += rho_l.restarts;
                    leg_rho_ops_sum += rho_l.group_ops;
                    e2e_leg_rho_log_r.push((r_leg as f64).log2());
                    e2e_leg_rho_log_ops.push((rho_l.group_ops as f64).log2());

                    let ic_l =
                        solve_moduli_s3_ic(&c_leg, g_leg, ql, r_leg, 4, hp_val, seed_l ^ 0x55AA);
                    assert!(ic_l.verified && ic_l.k_rec == kl);
                    e2e_leg_ic_verified += 1;
                    e2e_total_s3_checks += ic_l.s3_checks_passed;
                    leg_ic_ideal_sum += ic_l.idealized_calls;
                    leg_ic_charged_sum += ic_l.charged_ops;
                    e2e_leg_ic_log_r.push((r_leg as f64).log2());
                    e2e_leg_ic_log_ideal.push((ic_l.idealized_calls as f64).log2());
                    e2e_leg_ic_log_charged.push((ic_l.charged_ops as f64).log2());

                    // Cold SW cofactor-1 E_{A, B}
                    let ks = 1 + rng3.gen_range(n_sw - 1);
                    let qs = c_sw.scalar_mul(g_sw, ks);
                    let seed_s = cfg.panel3_seed ^ p.wrapping_mul(257) ^ ((t_idx as u64) << 20);
                    let rho_s = solve_pollard_rho_neg_w16(&c_sw, g_sw, qs, n_sw, seed_s);
                    assert!(rho_s.verified && rho_s.k_rec == ks);
                    e2e_sw_rho_verified += 1;
                    e2e_total_rho_restarts += rho_s.restarts;
                    sw_rho_ops_sum += rho_s.group_ops;
                    e2e_sw_rho_log_n.push((n_sw as f64).log2());
                    e2e_sw_rho_log_ops.push((rho_s.group_ops as f64).log2());

                    let j_sw = c_sw.j_invariant();
                    let ic_s =
                        solve_moduli_s3_ic(&c_sw, g_sw, qs, n_sw, 1, j_sw, seed_s ^ 0xAA55);
                    assert!(ic_s.verified && ic_s.k_rec == ks);
                    e2e_sw_ic_verified += 1;
                    e2e_total_s3_checks += ic_s.s3_checks_passed;
                    sw_ic_ideal_sum += ic_s.idealized_calls;
                    sw_ic_charged_sum += ic_s.charged_ops;
                    e2e_sw_ic_log_n.push((n_sw as f64).log2());
                    e2e_sw_ic_log_ideal.push((ic_s.idealized_calls as f64).log2());
                    e2e_sw_ic_log_charged.push((ic_s.charged_ops as f64).log2());
                }

                let tc = cfg.panel3_bench_targets_per_curve as f64;
                let lr = leg_rho_ops_sum as f64 / tc;
                let li = leg_ic_ideal_sum as f64 / tc;
                let lc = leg_ic_charged_sum as f64 / tc;
                let sr = sw_rho_ops_sum as f64 / tc;
                let si = sw_ic_ideal_sum as f64 / tc;
                let sc = sw_ic_charged_sum as f64 / tc;
                if lr < li {
                    e2e_leg_rho_wins_ideal += 1;
                }
                if lr < lc {
                    e2e_leg_rho_wins_charged += 1;
                }
                if sr < si {
                    e2e_sw_rho_wins_ideal += 1;
                }
                if sr < sc {
                    e2e_sw_rho_wins_charged += 1;
                }

                e2e_rows_json.push(format!(
                    "    {{\"bits\": {bits}, \"idx\": {c_idx}, \"p\": {p}, \"r_leg\": {r_leg}, \"n_sw\": {n_sw}, \"leg_rho_ops\": {lr:.2}, \"leg_ic_ideal\": {li:.2}, \"leg_ic_charged\": {lc:.2}, \"sw_rho_ops\": {sr:.2}, \"sw_ic_ideal\": {si:.2}, \"sw_ic_charged\": {sc:.2}}}"
                ));
            }
        }
    }

    // Compute Leakage Channel Statistics
    let st_hp_lsb = compute_channel_stats(&ch_hp_scores, &ch_leg_lsb);
    let st_hp_msb = compute_channel_stats(&ch_hp_scores, &ch_leg_msb);
    let st_j_lsb = compute_channel_stats(&ch_j_scores, &ch_leg_lsb);
    let st_lag_lsb = compute_channel_stats(&ch_lag_scores, &ch_leg_lsb);
    let st_ss_lsb = compute_channel_stats(&ch_ss_scores, &ch_leg_lsb);
    let st_sw_lag_lsb = compute_channel_stats(&ch_sw_lag_scores, &ch_sw_lsb);
    let st_ctrl_lag = compute_channel_stats(&ctrl_lag_scores, &ctrl_lag_labels);
    let (hp_rho_r, hp_rho_z) = pearson_r_and_z(&curve_hp_norm_vec, &curve_s_rho_vec);

    let all_cold_stats = [
        &st_hp_lsb,
        &st_hp_msb,
        &st_j_lsb,
        &st_lag_lsb,
        &st_ss_lsb,
        &st_sw_lag_lsb,
    ];
    let max_cold_abs_z = all_cold_stats
        .iter()
        .map(|s| s.z_auc.abs())
        .fold(0.0f64, f64::max);
    let max_cold_mi_bc = all_cold_stats
        .iter()
        .map(|s| s.mi_bc_bits)
        .fold(0.0f64, f64::max);
    let min_cold_auc = all_cold_stats
        .iter()
        .map(|s| s.auc)
        .fold(1.0f64, f64::min);
    let max_cold_auc = all_cold_stats
        .iter()
        .map(|s| s.auc)
        .fold(0.0f64, f64::max);

    let alpha_leg_rho = ols_slope(&e2e_leg_rho_log_r, &e2e_leg_rho_log_ops);
    let alpha_leg_ic_ideal = ols_slope(&e2e_leg_ic_log_r, &e2e_leg_ic_log_ideal);
    let alpha_leg_ic_charged = ols_slope(&e2e_leg_ic_log_r, &e2e_leg_ic_log_charged);
    let alpha_sw_rho = ols_slope(&e2e_sw_rho_log_n, &e2e_sw_rho_log_ops);
    let alpha_sw_ic_ideal = ols_slope(&e2e_sw_ic_log_n, &e2e_sw_ic_log_ideal);
    let alpha_sw_ic_charged = ols_slope(&e2e_sw_ic_log_n, &e2e_sw_ic_log_charged);

    let total_wall_s = total_t0.elapsed().as_secs_f64();

    // Format JSON output
    let json_out = format!(
        r#"{{
  "study_id": "PRIME-PICARD-FUCHS-IGUSA-MODULI-DEFORMATION-20261225",
  "expspec_id": "EXP-PFIM-001",
  "total_wall_s": {total_wall_s:.4},
  "panel1_summary": {{
    "primes_tested": {},
    "p_min": {},
    "p_max": {},
    "picard_fuchs_ode_pass": {p1_ode_pass},
    "igusa_simple_roots_pass": {p1_simple_roots_pass},
    "lambdas_exhaustively_checked": {p1_lambdas_total},
    "deuring_igusa_trace_match": {p1_deuring_match},
    "supersingular_equiv_match": {p1_ss_equiv_match},
    "total_fp_supersingular_roots": {p1_ss_roots_total}
  }},
  "panel1_rows": [
{}
  ],
  "panel2_summary": {{
    "primes_tested": {},
    "solves_per_arm": {p2_total_solves},
    "hp_ss_zero_verified": {p2_hp_ss_zero_verified},
    "mov_verified": {p2_mov_verified},
    "ph_verified": {p2_ph_verified},
    "cold_rho_verified": {p2_rho_verified},
    "alpha_mov": {alpha_mov_p2:.4},
    "alpha_ph": {alpha_ph_p2:.4},
    "alpha_cold_rho": {alpha_rho_p2:.4},
    "min_ph_speedup_16b_20b": {p2_min_ph_speedup:.3},
    "max_ph_speedup": {p2_max_ph_speedup:.3},
    "max_mov_speedup": {p2_max_mov_speedup:.3}
  }},
  "panel2_rows": [
{}
  ],
  "panel3_coprimality": {{
    "cold_legendre_curves": 32,
    "cold_sw_curves": 32,
    "leg_pairs_total": {leg_pairs_total},
    "leg_pairs_trace_distinct": {leg_pairs_trace_distinct},
    "leg_pairs_coprime": {leg_pairs_coprime},
    "leg_pairs_non_isog_shared_subgroup": {},
    "leg_weak_neighbors_checked": {leg_pairs_weak_coprime_checked},
    "leg_weak_neighbors_coprime": {leg_pairs_weak_coprime_ok},
    "sw_pairs_total": {sw_pairs_total},
    "sw_pairs_trace_distinct": {sw_pairs_trace_distinct},
    "sw_pairs_coprime": {sw_pairs_coprime},
    "sw_pairs_non_isog_shared_subgroup": {},
    "sw_weak_neighbors_checked": {sw_pairs_weak_coprime_checked},
    "sw_weak_neighbors_coprime": {sw_pairs_weak_coprime_ok}
  }},
  "panel3_leakage": {{
    "cold_legendre_targets": {},
    "cold_sw_targets": {},
    "cold_total_targets": {},
    "min_cold_auc": {min_cold_auc:.6},
    "max_cold_auc": {max_cold_auc:.6},
    "max_cold_mi_bc_bits": {max_cold_mi_bc:.6},
    "max_cold_abs_z": {max_cold_abs_z:.4},
    "hp_norm_vs_s_rho_r": {hp_rho_r:.4},
    "hp_norm_vs_s_rho_z": {hp_rho_z:.4},
    "ctrl_lagrange_total": {ctrl_lag_total},
    "ctrl_lagrange_exact_match": {ctrl_lag_exact_match},
    "ctrl_lagrange_auc": {:.6},
    "channels": {{
      "hp_deriv_lsb": {{"auc": {:.6}, "mi_plugin_bits": {:.6}, "mi_bc_bits": {:.6}, "z_auc": {:.4}, "n": {}}},
      "hp_deriv_msb": {{"auc": {:.6}, "mi_plugin_bits": {:.6}, "mi_bc_bits": {:.6}, "z_auc": {:.4}, "n": {}}},
      "j_neighbor_trace_lsb": {{"auc": {:.6}, "mi_plugin_bits": {:.6}, "mi_bc_bits": {:.6}, "z_auc": {:.4}, "n": {}}},
      "lambda_lagrange_extrap_lsb": {{"auc": {:.6}, "mi_plugin_bits": {:.6}, "mi_bc_bits": {:.6}, "z_auc": {:.4}, "n": {}}},
      "ss_residue_probe_lsb": {{"auc": {:.6}, "mi_plugin_bits": {:.6}, "mi_bc_bits": {:.6}, "z_auc": {:.4}, "n": {}}},
      "sw_b_lagrange_extrap_lsb": {{"auc": {:.6}, "mi_plugin_bits": {:.6}, "mi_bc_bits": {:.6}, "z_auc": {:.4}, "n": {}}}
    }}
  }},
  "panel3_e2e_summary": {{
    "leg_rho_verified": {e2e_leg_rho_verified},
    "leg_ic_verified": {e2e_leg_ic_verified},
    "sw_rho_verified": {e2e_sw_rho_verified},
    "sw_ic_verified": {e2e_sw_ic_verified},
    "total_s3_checks_passed": {e2e_total_s3_checks},
    "total_rho_restarts": {e2e_total_rho_restarts},
    "leg_rho_wins_vs_ic_ideal": {e2e_leg_rho_wins_ideal},
    "leg_rho_wins_vs_ic_charged": {e2e_leg_rho_wins_charged},
    "sw_rho_wins_vs_ic_ideal": {e2e_sw_rho_wins_ideal},
    "sw_rho_wins_vs_ic_charged": {e2e_sw_rho_wins_charged},
    "alpha_leg_rho": {alpha_leg_rho:.4},
    "alpha_leg_ic_ideal": {alpha_leg_ic_ideal:.4},
    "alpha_leg_ic_charged": {alpha_leg_ic_charged:.4},
    "alpha_sw_rho": {alpha_sw_rho:.4},
    "alpha_sw_ic_ideal": {alpha_sw_ic_ideal:.4},
    "alpha_sw_ic_charged": {alpha_sw_ic_charged:.4}
  }},
  "panel3_e2e_rows": [
{}
  ]
}}
"#,
        cfg.panel1_primes.len(),
        cfg.panel1_primes.first().copied().unwrap_or(0),
        cfg.panel1_primes.last().copied().unwrap_or(0),
        p1_rows_json.join(",\n"),
        cfg.panel2_bits.len() * cfg.panel2_curves_per_bit,
        p2_rows_json.join(",\n"),
        leg_pairs_trace_distinct.saturating_sub(leg_pairs_coprime),
        sw_pairs_trace_distinct.saturating_sub(sw_pairs_coprime),
        ch_leg_lsb.len(),
        ch_sw_lsb.len(),
        ch_leg_lsb.len() + ch_sw_lsb.len(),
        st_ctrl_lag.auc,
        st_hp_lsb.auc,
        st_hp_lsb.mi_plugin_bits,
        st_hp_lsb.mi_bc_bits,
        st_hp_lsb.z_auc,
        st_hp_lsb.n_samples,
        st_hp_msb.auc,
        st_hp_msb.mi_plugin_bits,
        st_hp_msb.mi_bc_bits,
        st_hp_msb.z_auc,
        st_hp_msb.n_samples,
        st_j_lsb.auc,
        st_j_lsb.mi_plugin_bits,
        st_j_lsb.mi_bc_bits,
        st_j_lsb.z_auc,
        st_j_lsb.n_samples,
        st_lag_lsb.auc,
        st_lag_lsb.mi_plugin_bits,
        st_lag_lsb.mi_bc_bits,
        st_lag_lsb.z_auc,
        st_lag_lsb.n_samples,
        st_ss_lsb.auc,
        st_ss_lsb.mi_plugin_bits,
        st_ss_lsb.mi_bc_bits,
        st_ss_lsb.z_auc,
        st_ss_lsb.n_samples,
        st_sw_lag_lsb.auc,
        st_sw_lag_lsb.mi_plugin_bits,
        st_sw_lag_lsb.mi_bc_bits,
        st_sw_lag_lsb.z_auc,
        st_sw_lag_lsb.n_samples,
        e2e_rows_json.join(",\n"),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    fs::write(&out_path, json_out).expect("write results.json");
    eprintln!(
        "Wave 82B probe complete in {total_wall_s:.3} s -> {out_path}\n  P1: {p1_ode_pass}/{} ODE, {p1_simple_roots_pass}/{} simple roots, {p1_deuring_match}/{p1_lambdas_total} Deuring-Igusa\n  P2: MOV alpha={alpha_mov_p2:.4} ({p2_mov_verified}/{p2_total_solves}), PH alpha={alpha_ph_p2:.4} ({p2_ph_verified}/{p2_total_solves}, max {p2_max_ph_speedup:.1}x), Rho alpha={alpha_rho_p2:.4}\n  P3 coprimality: Leg {leg_pairs_coprime}/{leg_pairs_total} (distinct trace {leg_pairs_trace_distinct}), SW {sw_pairs_coprime}/{sw_pairs_total} (distinct trace {sw_pairs_trace_distinct})\n  P3 leakage: AUC [{min_cold_auc:.4}, {max_cold_auc:.4}], max MI_bc={max_cold_mi_bc:.6}, max |Z|={max_cold_abs_z:.3}, ctrl AUC={:.4}\n  P3 E2E: Leg rho alpha={alpha_leg_rho:.4} vs IC ideal={alpha_leg_ic_ideal:.4}/charged={alpha_leg_ic_charged:.4}; SW rho alpha={alpha_sw_rho:.4} vs IC ideal={alpha_sw_ic_ideal:.4}/charged={alpha_sw_ic_charged:.4}",
        cfg.panel1_primes.len(),
        cfg.panel1_primes.len(),
        st_ctrl_lag.auc
    );
}
