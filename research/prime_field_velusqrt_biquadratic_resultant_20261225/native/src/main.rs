#![forbid(unsafe_code)]

use prime_velusqrt_biquad::{
    audit_additive_compression, build_ap_factor_base, build_cold_x_factor_base,
    calibrate_cold_hit_rates, evaluate_oracle_ceiling, find_mont_curve_with_ell_torsion,
    generate_prime_order_sw_curve, mont_codomain_a, ols_log2, poly_mul_ntt, poly_mul_schoolbook,
    run_panel2a_structured_ap, solve_hash_bsgs, solve_pollard_rho_w16, solve_poly_resultant_bsgs,
    velu_classic_eval, velu_sqrt_eval, MontCurve, MontPt, OlsFit, OpCounter, SplitMix64,
};
use std::collections::HashSet;
use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::time::Instant;

// Minimal exact zero-dep JSON extraction for SEEDS.json
fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|ch: char| !ch.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for {key}"))
}

fn extract_u64_array(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("invalid array element"))
        .collect()
}

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}, \"n\": {}}}",
        fit.slope, fit.intercept, fit.r2, fit.ci_low, fit.ci_high, fit.n
    )
}

fn two_adicity_for_bits(bits: u32) -> u32 {
    match bits {
        0..=13 => 8,
        14..=15 => 9,
        16..=17 => 10,
        _ => 11,
    }
}

fn grid_b_for_bits(bits: u32) -> usize {
    match bits {
        12 => 6,
        13 => 7,
        14 => 8,
        15 => 9,
        16 => 11,
        17 => 13,
        _ => 16,
    }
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
            other => panic!("unknown arg: {other}"),
        }
    }
    assert!(
        !seeds_path.is_empty() && !out_path.is_empty(),
        "usage: prime_velusqrt_biquad --seeds <SEEDS.json> --out <results.json>"
    );

    let t_total = Instant::now();
    let seeds_txt = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");

    let seed_p1_curve = extract_u64(&seeds_txt, "panel1_curve_gen");
    let seed_p1_pts = extract_u64(&seeds_txt, "panel1_eval_points");
    let seed_p2_curve = extract_u64(&seeds_txt, "panel2_curve_gen");
    let seed_p2a_q = extract_u64(&seeds_txt, "panel2a_queries");
    let seed_p2c_tgt = extract_u64(&seeds_txt, "panel2c_targets");
    let seed_p2c_rho = extract_u64(&seeds_txt, "panel2c_rho_walks");
    let seed_p3_cal = extract_u64(&seeds_txt, "panel3_hit_calibration");

    let p1_degrees = extract_u64_array(&seeds_txt, "panel1_isogeny_degrees");
    let p1_prime_bits: Vec<u32> = extract_u64_array(&seeds_txt, "prime_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let p1_two_adic = extract_u64(&seeds_txt, "min_ntt_two_adicity") as u32;
    let p1_pts_per_deg = extract_u64(&seeds_txt, "points_per_degree") as usize;
    let p1_repeats = extract_u64(&seeds_txt, "timing_repeats") as usize;

    let p2_curve_bits: Vec<u32> = extract_u64_array(&seeds_txt, "panel2_curve_bits")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let p2a_queries = extract_u64(&seeds_txt, "panel2a_queries_per_curve") as usize;
    let p2c_indices: Vec<usize> = extract_u64_array(&seeds_txt, "panel2c_curve_indices")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let p2c_targets = extract_u64(&seeds_txt, "panel2c_targets_per_curve") as usize;

    let p3_cal_trials = extract_u64(&seeds_txt, "calibration_trials_per_curve") as usize;
    let p3_asymp_bits: Vec<u32> = extract_u64_array(&seeds_txt, "asymptotic_bit_lengths")
        .into_iter()
        .map(|v| v as u32)
        .collect();

    // ========================================================================
    // PANEL 1: Live VeluSqrt (O(sqrt(ell))) vs Classical Velu (O(ell))
    // ========================================================================
    let mut rng_p1_c = SplitMix64::new(seed_p1_curve);
    let mut rng_p1_p = SplitMix64::new(seed_p1_pts);

    let mut p1_rows_json = Vec::new();
    let mut p1_log2_ell = Vec::new();
    let mut p1_log2_classic_fmul = Vec::new();
    let mut p1_log2_sqrt_fmul = Vec::new();
    let mut p1_log2_classic_ops30 = Vec::new();
    let mut p1_log2_sqrt_ops30 = Vec::new();
    let mut p1_total_pts = 0usize;
    let mut p1_exact_eq = 0usize;
    let mut p1_codomain_ok = 0usize;
    let mut p1_hom_total = 0usize;
    let mut p1_hom_ok = 0usize;
    let mut p1_beats_197_769 = 0usize;
    let mut p1_ratio_769_fmul = 0.0f64;

    for (&ell, &bits) in p1_degrees.iter().zip(p1_prime_bits.iter()) {
        let (curve, order, t_aff) =
            find_mont_curve_with_ell_torsion(bits, p1_two_adic, ell, &mut rng_p1_c);
        let t_x = match t_aff {
            MontPt::Aff(x, _) => x,
            MontPt::Inf => unreachable!(),
        };
        let a_cod = mont_codomain_a(&curve, t_aff, ell);
        let cod = MontCurve::new(curve.fp, a_cod);

        // Collect kernel abscissas to ensure P not in <T>
        let mut kern_xs = HashSet::with_capacity(ell as usize);
        let mut kcur = t_aff;
        for _ in 1..ell {
            if let MontPt::Aff(x, _) = kcur {
                kern_xs.insert(x);
            }
            kcur = curve.add_aff(kcur, t_aff);
        }

        let mut eval_pts = Vec::with_capacity(p1_pts_per_deg);
        let mut used_xs = HashSet::with_capacity(p1_pts_per_deg * 2);
        while eval_pts.len() < p1_pts_per_deg {
            let p = curve.random_point(&mut rng_p1_p);
            let MontPt::Aff(px, _) = p else { continue };
            if px == 0 || kern_xs.contains(&px) || !used_xs.insert(px) {
                continue;
            }
            eval_pts.push(p);
        }

        let mut eq_cnt = 0usize;
        let mut cod_cnt = 0usize;
        let mut classic_fmul_sum = 0u64;
        let mut classic_ops30_sum = 0u64;
        let mut sqrt_fmul_sum = 0u64;
        let mut sqrt_ops30_sum = 0u64;
        let mut grid_b = 0usize;
        let mut grid_bp = 0usize;
        let mut grid_k = 0usize;

        for &p in &eval_pts {
            let MontPt::Aff(px, _) = p else { unreachable!() };
            let mut cc = OpCounter::default();
            let mut cs = OpCounter::default();
            let x_cl = velu_classic_eval(&curve, t_x, ell, px, &mut cc);
            let (x_sq, b, bp, kl) = velu_sqrt_eval(&curve, t_x, ell, px, &mut cs);
            grid_b = b;
            grid_bp = bp;
            grid_k = kl;
            if x_cl == x_sq {
                eq_cnt += 1;
            }
            if cod.fp.legendre(cod.rhs(x_sq)) >= 0 {
                cod_cnt += 1;
            }
            classic_fmul_sum += cc.fmul;
            classic_ops30_sum += cc.ops30();
            sqrt_fmul_sum += cs.fmul;
            sqrt_ops30_sum += cs.ops30();
        }

        // Homomorphism check on 20 pairs: phi(P + Q) = +- phi(P) +- phi(Q) on E_{A'}
        let mut hom_cnt = 0usize;
        for h_idx in 0..20 {
            let p1 = eval_pts[h_idx];
            let p2 = eval_pts[h_idx + 20];
            let p12 = curve.add_aff(p1, p2);
            let (MontPt::Aff(x1, _), MontPt::Aff(x2, _), MontPt::Aff(x12, _)) = (p1, p2, p12) else {
                continue;
            };
            if x12 == 0 || kern_xs.contains(&x12) {
                continue;
            }
            let mut cs = OpCounter::default();
            let (im1_x, _, _, _) = velu_sqrt_eval(&curve, t_x, ell, x1, &mut cs);
            let (im2_x, _, _, _) = velu_sqrt_eval(&curve, t_x, ell, x2, &mut cs);
            let (im12_x, _, _, _) = velu_sqrt_eval(&curve, t_x, ell, x12, &mut cs);
            if let (Some(y1), Some(y2)) = (cod.fp.sqrt(cod.rhs(im1_x)), cod.fp.sqrt(cod.rhs(im2_x))) {
                let q1 = MontPt::Aff(im1_x, y1);
                let q2 = MontPt::Aff(im2_x, y2);
                let sum_plus = cod.add_aff(q1, q2);
                let sum_minus = cod.add_aff(q1, cod.neg_aff(q2));
                let ok_p = matches!(sum_plus, MontPt::Aff(x, _) if x == im12_x);
                let ok_m = matches!(sum_minus, MontPt::Aff(x, _) if x == im12_x);
                p1_hom_total += 1;
                if ok_p || ok_m {
                    hom_cnt += 1;
                    p1_hom_ok += 1;
                }
            }
        }

        // Median timing over p1_repeats runs on 40 points
        let sample_n = 40.min(eval_pts.len());
        let mut t_classic_us = Vec::with_capacity(p1_repeats);
        let mut t_sqrt_us = Vec::with_capacity(p1_repeats);
        for _ in 0..p1_repeats {
            let t0 = Instant::now();
            let mut dummy = OpCounter::default();
            let mut acc = 0u64;
            for &p in &eval_pts[..sample_n] {
                if let MontPt::Aff(px, _) = p {
                    acc ^= velu_classic_eval(&curve, t_x, ell, px, &mut dummy);
                }
            }
            std::hint::black_box(acc);
            t_classic_us.push(t0.elapsed().as_secs_f64() * 1e6 / sample_n as f64);

            let t1 = Instant::now();
            let mut dummy2 = OpCounter::default();
            let mut acc2 = 0u64;
            for &p in &eval_pts[..sample_n] {
                if let MontPt::Aff(px, _) = p {
                    acc2 ^= velu_sqrt_eval(&curve, t_x, ell, px, &mut dummy2).0;
                }
            }
            std::hint::black_box(acc2);
            t_sqrt_us.push(t1.elapsed().as_secs_f64() * 1e6 / sample_n as f64);
        }
        t_classic_us.sort_by(|a, b| a.total_cmp(b));
        t_sqrt_us.sort_by(|a, b| a.total_cmp(b));
        let med_classic_us = t_classic_us[p1_repeats / 2];
        let med_sqrt_us = t_sqrt_us[p1_repeats / 2];

        let mean_cl_fmul = classic_fmul_sum as f64 / eval_pts.len() as f64;
        let mean_sq_fmul = sqrt_fmul_sum as f64 / eval_pts.len() as f64;
        let mean_cl_ops30 = classic_ops30_sum as f64 / eval_pts.len() as f64;
        let mean_sq_ops30 = sqrt_ops30_sum as f64 / eval_pts.len() as f64;
        let fmul_speedup = mean_cl_fmul / mean_sq_fmul;

        if ell >= 197 && mean_sq_fmul < mean_cl_fmul {
            p1_beats_197_769 += 1;
        }
        if ell == 769 {
            p1_ratio_769_fmul = fmul_speedup;
        }

        p1_total_pts += eval_pts.len();
        p1_exact_eq += eq_cnt;
        p1_codomain_ok += cod_cnt;

        p1_log2_ell.push((ell as f64).log2());
        p1_log2_classic_fmul.push(mean_cl_fmul.log2());
        p1_log2_sqrt_fmul.push(mean_sq_fmul.log2());
        p1_log2_classic_ops30.push(mean_cl_ops30.log2());
        p1_log2_sqrt_ops30.push(mean_sq_ops30.log2());

        p1_rows_json.push(format!(
            "{{\"ell\": {}, \"p\": {}, \"bits\": {}, \"a\": {}, \"order\": {}, \"b\": {}, \"bp\": {}, \"k_left\": {}, \"points_tested\": {}, \"exact_eq\": {}, \"codomain_ok\": {}, \"hom_ok\": {}, \"classic_fmul\": {:.1}, \"velusqrt_fmul\": {:.1}, \"fmul_speedup\": {:.4}, \"classic_ops30\": {:.1}, \"velusqrt_ops30\": {:.1}, \"classic_us\": {:.3}, \"velusqrt_us\": {:.3}}}",
            ell, curve.fp.p, bits, curve.a, order, grid_b, grid_bp, grid_k, eval_pts.len(),
            eq_cnt, cod_cnt, hom_cnt, mean_cl_fmul, mean_sq_fmul, fmul_speedup,
            mean_cl_ops30, mean_sq_ops30, med_classic_us, med_sqrt_us
        ));
    }

    let p1_ols_classic_fmul = ols_log2(&p1_log2_ell, &p1_log2_classic_fmul);
    let p1_ols_sqrt_fmul = ols_log2(&p1_log2_ell, &p1_log2_sqrt_fmul);
    let p1_ols_classic_ops30 = ols_log2(&p1_log2_ell, &p1_log2_classic_ops30);
    let p1_ols_sqrt_ops30 = ols_log2(&p1_log2_ell, &p1_log2_sqrt_ops30);

    // ========================================================================
    // PANEL 2: Structured B_AP vs Cold B_x Compression (24 Curves) + 64/64 Cold Solves
    // ========================================================================
    let mut rng_p2_c = SplitMix64::new(seed_p2_curve);
    let mut rng_p2a = SplitMix64::new(seed_p2a_q);
    let mut rng_p2c_tgt = SplitMix64::new(seed_p2c_tgt);
    let mut rng_p2c_rho = SplitMix64::new(seed_p2c_rho);
    let mut rng_p3_cal = SplitMix64::new(seed_p3_cal);

    let mut curves = Vec::with_capacity(p2_curve_bits.len());
    let mut p2_ntt_verified = 0usize;
    let mut p2a_total_q = 0usize;
    let mut p2a_total_eq = 0usize;

    let mut p2_curve_rows_json = Vec::new();
    let mut p3_cal_rows_json = Vec::new();
    let mut bx_energy_ratios = Vec::new();
    let mut ap_energy_ratios = Vec::new();
    let mut bx_cover_ratios = Vec::new();
    let mut ap_cover_ratios = Vec::new();
    let mut bx_overlap_fracs = Vec::new();
    let mut bx_overlap_18b = Vec::new();
    let mut bx_cover_18b = Vec::new();
    let mut m2_cal_ratios = Vec::new();
    let mut m3_cal_ratios = Vec::new();
    let mut p3_total_trials = 0usize;

    for (idx, &bits) in p2_curve_bits.iter().enumerate() {
        let curve = generate_prime_order_sw_curve(bits, two_adicity_for_bits(bits), &mut rng_p2_c);

        // Verify 100% native radix-2 NTT vs schoolbook on degree-64 polynomials
        let a_poly: Vec<u64> = (0..64).map(|_| rng_p2_c.next_range(curve.fp.p)).collect();
        let b_poly: Vec<u64> = (0..64).map(|_| rng_p2_c.next_range(curve.fp.p)).collect();
        let mut c1 = OpCounter::default();
        let mut c2 = OpCounter::default();
        if poly_mul_schoolbook(curve.fp, &a_poly, &b_poly, &mut c1)
            == poly_mul_ntt(curve.fp, &a_poly, &b_poly, &mut c2)
        {
            p2_ntt_verified += 1;
        }

        let grid_b = grid_b_for_bits(bits);
        let m = grid_b * grid_b;

        // Panel 2A: Structured B_AP positive control
        let ap_audit = run_panel2a_structured_ap(&curve, grid_b, p2a_queries, &mut rng_p2a);
        p2a_total_q += ap_audit.queries;
        p2a_total_eq += ap_audit.exact_matches;

        // Panel 2B: Exact additive compression audit on B_AP vs size-matched cold B_x
        let b_ap = build_ap_factor_base(&curve, m);
        let (b_x, x_max) = build_cold_x_factor_base(&curve, m);
        let ap_comp = audit_additive_compression(&curve, &b_ap);
        let bx_comp = audit_additive_compression(&curve, &b_x);

        bx_energy_ratios.push(bx_comp.sidon_energy_ratio);
        ap_energy_ratios.push(ap_comp.sidon_energy_ratio);
        bx_cover_ratios.push(bx_comp.greedy_cover_ratio);
        ap_cover_ratios.push(ap_comp.greedy_cover_ratio);
        bx_overlap_fracs.push(bx_comp.max_shift_overlap_frac);
        if bits == 18 {
            bx_overlap_18b.push(bx_comp.max_shift_overlap_frac);
            bx_cover_18b.push(bx_comp.greedy_cover_ratio);
        }

        p2_curve_rows_json.push(format!(
            "{{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"m\": {}, \"grid_b\": {}, \"x_max\": {}, \"p2a_eq\": {}, \"p2a_q\": {}, \"ap_grid_comp\": {:.4}, \"ap_energy_ratio\": {:.3}, \"ap_cover_ratio\": {:.4}, \"bx_max_overlap\": {}, \"bx_overlap_frac\": {:.4}, \"bx_signed_overlap\": {}, \"bx_energy_ratio\": {:.4}, \"bx_cover_cost\": {}, \"bx_cover_ratio\": {:.4}, \"bx_savings_pct\": {:.2}}}",
            idx, bits, curve.fp.p, curve.order, m, grid_b, x_max,
            ap_audit.exact_matches, ap_audit.queries, ap_audit.ap_gen_compression,
            ap_comp.sidon_energy_ratio, ap_comp.greedy_cover_ratio,
            bx_comp.max_shift_overlap, bx_comp.max_shift_overlap_frac,
            bx_comp.signed_max_shift_overlap, bx_comp.sidon_energy_ratio,
            bx_comp.greedy_cover_cost, bx_comp.greedy_cover_ratio,
            bx_comp.compression_savings_pct
        ));

        // Panel 3 Live Hit-Rate Calibration
        let test_m3 = bits <= 14;
        let cal = calibrate_cold_hit_rates(&curve, &b_x, p3_cal_trials, test_m3, &mut rng_p3_cal);
        p3_total_trials += cal.trials;
        m2_cal_ratios.push(cal.m2_ratio);
        if cal.m3_tested {
            m3_cal_ratios.push(cal.m3_ratio);
        }
        p3_cal_rows_json.push(format!(
            "{{\"idx\": {}, \"bits\": {}, \"order\": {}, \"card_b\": {}, \"m2_hits\": {}, \"m2_emp\": {:.6}, \"m2_theory\": {:.6}, \"m2_ratio\": {:.4}, \"m3_tested\": {}, \"m3_hits\": {}, \"m3_emp\": {:.6}, \"m3_theory\": {:.6}, \"m3_ratio\": {:.4}}}",
            idx, bits, cal.order, cal.card_b, cal.m2_hits, cal.m2_emp_prob,
            cal.m2_theory_prob, cal.m2_ratio, cal.m3_tested, cal.m3_hits,
            cal.m3_emp_prob, cal.m3_theory_prob, cal.m3_ratio
        ));

        curves.push((bits, curve));
    }

    // Panel 2C: 64/64 verified cold ECDLP solves (16 curves x 4 targets)
    let mut p2c_solves_total = 0usize;
    let mut p2c_poly_ok = 0usize;
    let mut p2c_hash_ok = 0usize;
    let mut p2c_rho_ok = 0usize;
    let mut p2c_poly_slower_ops_all = 0usize;
    let mut p2c_poly_slower_wall_all = 0usize;
    let mut max_rho_bytes = 0usize;

    let mut log2_n_vec = Vec::new();
    let mut log2_poly_ops30 = Vec::new();
    let mut log2_hash_ops30 = Vec::new();
    let mut log2_rho_ops30 = Vec::new();
    let mut log2_poly_fmul = Vec::new();
    let mut log2_hash_fmul = Vec::new();
    let mut log2_rho_fmul = Vec::new();
    let mut log2_poly_ms = Vec::new();
    let mut log2_hash_ms = Vec::new();
    let mut log2_rho_ms = Vec::new();

    let mut p2c_curve_agg_json = Vec::new();
    let mut ops30_poly_18b = Vec::new();
    let mut ops30_hash_18b = Vec::new();
    let mut ops30_rho_18b = Vec::new();
    let mut ms_poly_18b = Vec::new();
    let mut ms_hash_18b = Vec::new();
    let mut ms_rho_18b = Vec::new();
    let mut ram_poly_18b = Vec::new();
    let mut ram_hash_18b = Vec::new();

    for &cidx in &p2c_indices {
        let (bits, curve) = curves[cidx];
        let mut poly_ops_c = 0u64;
        let mut hash_ops_c = 0u64;
        let mut rho_ops_c = 0u64;
        let mut poly_ms_c = 0.0f64;
        let mut hash_ms_c = 0.0f64;
        let mut rho_ms_c = 0.0f64;
        let mut poly_ram_c = 0usize;
        let mut hash_ram_c = 0usize;

        for _ in 0..p2c_targets {
            let k_secret = 2 + rng_p2c_tgt.next_range(curve.order - 3);
            let q = curve.scalar_mul_uncounted(curve.gen, k_secret);

            let t0 = Instant::now();
            let r_poly = solve_poly_resultant_bsgs(&curve, q, &mut rng_p2c_tgt);
            let poly_ms = t0.elapsed().as_secs_f64() * 1e3;

            let t1 = Instant::now();
            let r_hash = solve_hash_bsgs(&curve, q);
            let hash_ms = t1.elapsed().as_secs_f64() * 1e3;

            let t2 = Instant::now();
            let r_rho = solve_pollard_rho_w16(&curve, q, &mut rng_p2c_rho);
            let rho_ms = t2.elapsed().as_secs_f64() * 1e3;

            p2c_solves_total += 1;
            if r_poly.verified && r_poly.k_rec == k_secret {
                p2c_poly_ok += 1;
            }
            if r_hash.verified && r_hash.k_rec == k_secret {
                p2c_hash_ok += 1;
            }
            if r_rho.verified && r_rho.k_rec == k_secret {
                p2c_rho_ok += 1;
            }
            if r_poly.ops30 > r_hash.ops30 && r_poly.ops30 > r_rho.ops30 {
                p2c_poly_slower_ops_all += 1;
            }
            if poly_ms > hash_ms && poly_ms > rho_ms {
                p2c_poly_slower_wall_all += 1;
            }
            if r_rho.peak_bytes > max_rho_bytes {
                max_rho_bytes = r_rho.peak_bytes;
            }

            let ln = (curve.order as f64).log2();
            log2_n_vec.push(ln);
            log2_poly_ops30.push((r_poly.ops30 as f64).log2());
            log2_hash_ops30.push((r_hash.ops30 as f64).log2());
            log2_rho_ops30.push((r_rho.ops30 as f64).log2());
            log2_poly_fmul.push((r_poly.fmul.max(1) as f64).log2());
            log2_hash_fmul.push((r_hash.fmul.max(1) as f64).log2());
            log2_rho_fmul.push((r_rho.fmul.max(1) as f64).log2());
            log2_poly_ms.push(poly_ms.max(1e-6).log2());
            log2_hash_ms.push(hash_ms.max(1e-6).log2());
            log2_rho_ms.push(rho_ms.max(1e-6).log2());

            poly_ops_c += r_poly.ops30;
            hash_ops_c += r_hash.ops30;
            rho_ops_c += r_rho.ops30;
            poly_ms_c += poly_ms;
            hash_ms_c += hash_ms;
            rho_ms_c += rho_ms;
            poly_ram_c = poly_ram_c.max(r_poly.peak_bytes);
            hash_ram_c = hash_ram_c.max(r_hash.peak_bytes);

            if bits == 18 {
                ops30_poly_18b.push(r_poly.ops30 as f64);
                ops30_hash_18b.push(r_hash.ops30 as f64);
                ops30_rho_18b.push(r_rho.ops30 as f64);
                ms_poly_18b.push(poly_ms);
                ms_hash_18b.push(hash_ms);
                ms_rho_18b.push(rho_ms);
                ram_poly_18b.push(r_poly.peak_bytes as f64);
                ram_hash_18b.push(r_hash.peak_bytes as f64);
            }
        }

        let tf = p2c_targets as f64;
        p2c_curve_agg_json.push(format!(
            "{{\"curve_idx\": {}, \"bits\": {}, \"order\": {}, \"poly_mean_ops30\": {:.1}, \"hash_mean_ops30\": {:.1}, \"rho_mean_ops30\": {:.1}, \"poly_mean_ms\": {:.4}, \"hash_mean_ms\": {:.4}, \"rho_mean_ms\": {:.4}, \"poly_peak_bytes\": {}, \"hash_peak_bytes\": {}, \"rho_peak_bytes\": {}}}",
            cidx, bits, curve.order,
            poly_ops_c as f64 / tf, hash_ops_c as f64 / tf, rho_ops_c as f64 / tf,
            poly_ms_c / tf, hash_ms_c / tf, rho_ms_c / tf,
            poly_ram_c, hash_ram_c, max_rho_bytes
        ));
    }

    let ols_poly_ops30 = ols_log2(&log2_n_vec, &log2_poly_ops30);
    let ols_hash_ops30 = ols_log2(&log2_n_vec, &log2_hash_ops30);
    let ols_rho_ops30 = ols_log2(&log2_n_vec, &log2_rho_ops30);
    let ols_poly_fmul = ols_log2(&log2_n_vec, &log2_poly_fmul);
    let ols_hash_fmul = ols_log2(&log2_n_vec, &log2_hash_fmul);
    let ols_rho_fmul = ols_log2(&log2_n_vec, &log2_rho_fmul);
    let ols_poly_ms = ols_log2(&log2_n_vec, &log2_poly_ms);
    let ols_hash_ms = ols_log2(&log2_n_vec, &log2_hash_ms);
    let ols_rho_ms = ols_log2(&log2_n_vec, &log2_rho_ms);

    // ========================================================================
    // PANEL 3: Hypothetical O(sqrt(|B|))-Oracle Ceiling Audit (2^16..2^256)
    // ========================================================================
    let oracle_rows = evaluate_oracle_ceiling(&p3_asymp_bits);
    let o_xs: Vec<f64> = oracle_rows.iter().map(|r| r.bits as f64).collect();
    let o_y_rho: Vec<f64> = oracle_rows.iter().map(|r| r.log2_rho).collect();
    let o_y_m2q: Vec<f64> = oracle_rows.iter().map(|r| r.log2_m2_quad_la).collect();
    let o_y_m2l: Vec<f64> = oracle_rows.iter().map(|r| r.log2_m2_linear_la).collect();
    let o_y_m3l: Vec<f64> = oracle_rows.iter().map(|r| r.log2_m3_looped_quad_la).collect();
    let o_y_m3m: Vec<f64> = oracle_rows
        .iter()
        .map(|r| r.log2_m3_magic_sqrt_quad_la)
        .collect();

    let ols_o_rho = ols_log2(&o_xs, &o_y_rho);
    let ols_o_m2q = ols_log2(&o_xs, &o_y_m2q);
    let ols_o_m2l = ols_log2(&o_xs, &o_y_m2l);
    let ols_o_m3l = ols_log2(&o_xs, &o_y_m3l);
    let ols_o_m3m = ols_log2(&o_xs, &o_y_m3m);

    let oracle_rows_json: Vec<String> = oracle_rows
        .iter()
        .map(|r| {
            format!(
                "{{\"bits\": {}, \"log2_rho\": {:.4}, \"log2_m2_quad_la\": {:.4}, \"log2_m2_linear_la\": {:.4}, \"log2_m3_looped_quad_la\": {:.4}, \"log2_m3_magic_sqrt_quad_la\": {:.4}, \"gap_bits_m2_quad\": {:.4}, \"gap_bits_m2_linear\": {:.4}, \"gap_bits_m3_magic\": {:.4}}}",
                r.bits, r.log2_rho, r.log2_m2_quad_la, r.log2_m2_linear_la,
                r.log2_m3_looped_quad_la, r.log2_m3_magic_sqrt_quad_la,
                r.gap_bits_m2_quad_vs_rho, r.gap_bits_m2_linear_vs_rho, r.gap_bits_m3_magic_vs_rho
            )
        })
        .collect();

    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len().max(1) as f64;
    let median = |v: &[f64]| -> f64 {
        let mut s = v.to_vec();
        s.sort_by(|a, b| a.total_cmp(b));
        if s.is_empty() {
            0.0
        } else if s.len() % 2 == 1 {
            s[s.len() / 2]
        } else {
            0.5 * (s[s.len() / 2 - 1] + s[s.len() / 2])
        }
    };

    let mean_poly_18b = mean(&ops30_poly_18b);
    let mean_hash_18b = mean(&ops30_hash_18b);
    let mean_rho_18b = mean(&ops30_rho_18b);
    let row_256 = oracle_rows.last().unwrap();
    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Emit compact, clean JSON
    let mut json = String::with_capacity(32 * 1024);
    writeln!(&mut json, "{{").unwrap();
    writeln!(
        &mut json,
        "  \"study_id\": \"PRIME-VELUSQRT-BIQUADRATIC-RESULTANT-20261225\","
    )
    .unwrap();
    writeln!(&mut json, "  \"total_wall_s\": {:.4},", total_wall_s).unwrap();
    writeln!(&mut json, "  \"panel1_summary\": {{").unwrap();
    writeln!(&mut json, "    \"degrees_tested\": {},", p1_degrees.len()).unwrap();
    writeln!(&mut json, "    \"total_points\": {},", p1_total_pts).unwrap();
    writeln!(&mut json, "    \"exact_eq_points\": {},", p1_exact_eq).unwrap();
    writeln!(&mut json, "    \"codomain_ok_points\": {},", p1_codomain_ok).unwrap();
    writeln!(&mut json, "    \"hom_total\": {},", p1_hom_total).unwrap();
    writeln!(&mut json, "    \"hom_ok\": {},", p1_hom_ok).unwrap();
    writeln!(
        &mut json,
        "    \"velusqrt_beats_classic_197_769\": {},",
        p1_beats_197_769
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"ell_769_fmul_speedup\": {:.4},",
        p1_ratio_769_fmul
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"ols_classic_fmul\": {},",
        fmt_ols(&p1_ols_classic_fmul)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"ols_velusqrt_fmul\": {},",
        fmt_ols(&p1_ols_sqrt_fmul)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"ols_classic_ops30\": {},",
        fmt_ols(&p1_ols_classic_ops30)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"ols_velusqrt_ops30\": {}",
        fmt_ols(&p1_ols_sqrt_ops30)
    )
    .unwrap();
    writeln!(&mut json, "  }},").unwrap();
    writeln!(
        &mut json,
        "  \"panel1_rows\": [\n    {}\n  ],",
        p1_rows_json.join(",\n    ")
    )
    .unwrap();

    writeln!(&mut json, "  \"panel2_summary\": {{").unwrap();
    writeln!(&mut json, "    \"total_curves\": {},", curves.len()).unwrap();
    writeln!(&mut json, "    \"ntt_verified_curves\": {},", p2_ntt_verified).unwrap();
    writeln!(&mut json, "    \"panel2a_queries\": {},", p2a_total_q).unwrap();
    writeln!(&mut json, "    \"panel2a_exact_matches\": {},", p2a_total_eq).unwrap();
    writeln!(
        &mut json,
        "    \"bx_mean_energy_ratio\": {:.4},",
        mean(&bx_energy_ratios)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"ap_mean_energy_ratio\": {:.4},",
        mean(&ap_energy_ratios)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"bx_mean_cover_ratio\": {:.4},",
        mean(&bx_cover_ratios)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"bx_min_cover_ratio\": {:.4},",
        bx_cover_ratios
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"bx_18b_mean_cover_ratio\": {:.4},",
        mean(&bx_cover_18b)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"ap_mean_cover_ratio\": {:.4},",
        mean(&ap_cover_ratios)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"bx_mean_overlap_frac\": {:.4},",
        mean(&bx_overlap_fracs)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"bx_18b_mean_overlap_frac\": {:.4},",
        mean(&bx_overlap_18b)
    )
    .unwrap();
    writeln!(&mut json, "    \"panel2c_total_solves\": {},", p2c_solves_total).unwrap();
    writeln!(&mut json, "    \"panel2c_poly_verified\": {},", p2c_poly_ok).unwrap();
    writeln!(&mut json, "    \"panel2c_hash_verified\": {},", p2c_hash_ok).unwrap();
    writeln!(&mut json, "    \"panel2c_rho_verified\": {},", p2c_rho_ok).unwrap();
    writeln!(
        &mut json,
        "    \"panel2c_poly_slower_ops30_all\": {},",
        p2c_poly_slower_ops_all
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"panel2c_poly_slower_wall_all\": {},",
        p2c_poly_slower_wall_all
    )
    .unwrap();
    writeln!(&mut json, "    \"max_rho_peak_bytes\": {},", max_rho_bytes).unwrap();
    writeln!(&mut json, "    \"bits18_poly_mean_ops30\": {:.1},", mean_poly_18b).unwrap();
    writeln!(&mut json, "    \"bits18_hash_mean_ops30\": {:.1},", mean_hash_18b).unwrap();
    writeln!(&mut json, "    \"bits18_rho_mean_ops30\": {:.1},", mean_rho_18b).unwrap();
    writeln!(
        &mut json,
        "    \"bits18_poly_over_hash_ops30\": {:.2},",
        mean_poly_18b / mean_hash_18b
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"bits18_poly_over_rho_ops30\": {:.2},",
        mean_poly_18b / mean_rho_18b
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"bits18_poly_mean_ms\": {:.4},",
        mean(&ms_poly_18b)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"bits18_hash_mean_ms\": {:.4},",
        mean(&ms_hash_18b)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"bits18_rho_mean_ms\": {:.4},",
        mean(&ms_rho_18b)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"bits18_poly_mean_ram_bytes\": {:.0},",
        mean(&ram_poly_18b)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"bits18_hash_mean_ram_bytes\": {:.0},",
        mean(&ram_hash_18b)
    )
    .unwrap();
    writeln!(&mut json, "    \"ols_ops30\": {{").unwrap();
    writeln!(
        &mut json,
        "      \"poly_resultant_bsgs\": {},",
        fmt_ols(&ols_poly_ops30)
    )
    .unwrap();
    writeln!(&mut json, "      \"hash_bsgs\": {},", fmt_ols(&ols_hash_ops30)).unwrap();
    writeln!(
        &mut json,
        "      \"pollard_rho_w16\": {}",
        fmt_ols(&ols_rho_ops30)
    )
    .unwrap();
    writeln!(&mut json, "    }},").unwrap();
    writeln!(&mut json, "    \"ols_fmul\": {{").unwrap();
    writeln!(
        &mut json,
        "      \"poly_resultant_bsgs\": {},",
        fmt_ols(&ols_poly_fmul)
    )
    .unwrap();
    writeln!(&mut json, "      \"hash_bsgs\": {},", fmt_ols(&ols_hash_fmul)).unwrap();
    writeln!(
        &mut json,
        "      \"pollard_rho_w16\": {}",
        fmt_ols(&ols_rho_fmul)
    )
    .unwrap();
    writeln!(&mut json, "    }},").unwrap();
    writeln!(&mut json, "    \"ols_wall_ms\": {{").unwrap();
    writeln!(
        &mut json,
        "      \"poly_resultant_bsgs\": {},",
        fmt_ols(&ols_poly_ms)
    )
    .unwrap();
    writeln!(&mut json, "      \"hash_bsgs\": {},", fmt_ols(&ols_hash_ms)).unwrap();
    writeln!(
        &mut json,
        "      \"pollard_rho_w16\": {}",
        fmt_ols(&ols_rho_ms)
    )
    .unwrap();
    writeln!(&mut json, "    }}").unwrap();
    writeln!(&mut json, "  }},").unwrap();
    writeln!(
        &mut json,
        "  \"panel2_curves\": [\n    {}\n  ],",
        p2_curve_rows_json.join(",\n    ")
    )
    .unwrap();
    writeln!(
        &mut json,
        "  \"panel2c_curves\": [\n    {}\n  ],",
        p2c_curve_agg_json.join(",\n    ")
    )
    .unwrap();

    writeln!(&mut json, "  \"panel3_summary\": {{").unwrap();
    writeln!(&mut json, "    \"calibration_total_trials\": {},", p3_total_trials).unwrap();
    writeln!(
        &mut json,
        "    \"m2_median_emp_over_theory\": {:.4},",
        median(&m2_cal_ratios)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"m2_mean_emp_over_theory\": {:.4},",
        mean(&m2_cal_ratios)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"m3_median_emp_over_theory\": {:.4},",
        median(&m3_cal_ratios)
    )
    .unwrap();
    writeln!(&mut json, "    \"ols_rho\": {},", fmt_ols(&ols_o_rho)).unwrap();
    writeln!(&mut json, "    \"ols_m2_quad_la\": {},", fmt_ols(&ols_o_m2q)).unwrap();
    writeln!(&mut json, "    \"ols_m2_linear_la\": {},", fmt_ols(&ols_o_m2l)).unwrap();
    writeln!(
        &mut json,
        "    \"ols_m3_looped_quad_la\": {},",
        fmt_ols(&ols_o_m3l)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"ols_m3_magic_sqrt_quad_la\": {},",
        fmt_ols(&ols_o_m3m)
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"bits256_gap_m2_quad_vs_rho\": {:.4},",
        row_256.gap_bits_m2_quad_vs_rho
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"bits256_gap_m2_linear_vs_rho\": {:.4},",
        row_256.gap_bits_m2_linear_vs_rho
    )
    .unwrap();
    writeln!(
        &mut json,
        "    \"bits256_gap_m3_magic_vs_rho\": {:.4}",
        row_256.gap_bits_m3_magic_vs_rho
    )
    .unwrap();
    writeln!(&mut json, "  }},").unwrap();
    writeln!(
        &mut json,
        "  \"panel3_calibration\": [\n    {}\n  ],",
        p3_cal_rows_json.join(",\n    ")
    )
    .unwrap();
    writeln!(
        &mut json,
        "  \"panel3_oracle_ceiling\": [\n    {}\n  ]",
        oracle_rows_json.join(",\n    ")
    )
    .unwrap();
    writeln!(&mut json, "}}").unwrap();

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_path, &json).expect("failed to write results.json");

    println!(
        "Wave 65D complete in {:.3}s ({} bytes): P1 {}/{} eq (VeluSqrt slope {:.4} vs Classic {:.4}, 769 speedup {:.2}x); P2A {}/{} AP parity; P2B Bx cover {:.4} (energy {:.3}); P2C {}/{} poly/hash/rho (poly {:.4} vs hash {:.4} vs rho {:.4}, 18b {:.1}x hash); P3 256b gaps +{:.1}b / +{:.1}b",
        total_wall_s,
        json.len(),
        p1_exact_eq,
        p1_total_pts,
        p1_ols_sqrt_fmul.slope,
        p1_ols_classic_fmul.slope,
        p1_ratio_769_fmul,
        p2a_total_eq,
        p2a_total_q,
        mean(&bx_cover_ratios),
        mean(&bx_energy_ratios),
        p2c_poly_ok,
        p2c_solves_total,
        ols_poly_ops30.slope,
        ols_hash_ops30.slope,
        ols_rho_ops30.slope,
        mean_poly_18b / mean_hash_18b,
        row_256.gap_bits_m2_quad_vs_rho,
        row_256.gap_bits_m2_linear_vs_rho,
    );
}
