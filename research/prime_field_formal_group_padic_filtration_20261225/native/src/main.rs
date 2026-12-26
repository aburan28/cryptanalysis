#![forbid(unsafe_code)]

use prime_formal_group_padic::*;
use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

/// Minimal zero-dep extractor for integer fields and arrays from our fixed-schema SEEDS.json.
fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("invalid u64")
}

fn parse_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{}\"", key);
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let lbrack = rest.find('[').expect("missing [");
    let rbrack = rest[lbrack + 1..].find(']').expect("missing ]");
    let inner = &rest[lbrack + 1..lbrack + 1 + rbrack];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().expect("invalid u32"))
        .collect()
}

fn fmt_ols(o: OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6},\"n\":{}}}",
        o.slope, o.intercept, o.r2, o.ci_low, o.ci_high, o.n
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

    let wall_start = Instant::now();
    let seeds_txt = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");

    let s_anom_gen = parse_u64_field(&seeds_txt, "panel1_anomalous_gen");
    let s_kern_pairs = parse_u64_field(&seeds_txt, "panel1_kernel_pairs");
    let s_anom_tgt = parse_u64_field(&seeds_txt, "panel1_anomalous_targets");
    let s_anom_lifts = parse_u64_field(&seeds_txt, "panel1_anomalous_lifts");
    let s_anom_rho = parse_u64_field(&seeds_txt, "panel1_anomalous_rho");
    let s_ord_gen = parse_u64_field(&seeds_txt, "panel2_ordinary_gen");
    let s_ord_tgt = parse_u64_field(&seeds_txt, "panel2_ordinary_targets");
    let s_p3_lifts = parse_u64_field(&seeds_txt, "panel3_random_lifts");
    let s_p3_cold = parse_u64_field(&seeds_txt, "panel3_cold_targets");
    let s_p4_rho = parse_u64_field(&seeds_txt, "panel4_rho_seeds");

    let anom_bits = parse_u32_array(&seeds_txt, "panel1_anomalous_bits");
    let ord_bits = parse_u32_array(&seeds_txt, "panel2_ordinary_bits");
    let kernel_pairs_per_curve = parse_u64_field(&seeds_txt, "kernel_pairs_per_curve") as usize;
    let anom_lifts_per_curve = parse_u64_field(&seeds_txt, "random_lifts_per_curve") as usize;
    let ord_lifts_per_curve = 20usize;
    let affine_shifts_per_curve = parse_u64_field(&seeds_txt, "affine_shifts_per_curve") as usize;
    let cold_targets_per_curve = parse_u64_field(&seeds_txt, "cold_targets_per_curve") as usize;
    let higher_digit_targets = parse_u64_field(&seeds_txt, "higher_digit_targets_per_curve") as usize;
    let rho_seeds_per_curve = parse_u64_field(&seeds_txt, "rho_seeds_per_curve") as usize;

    // =========================================================================
    // PANEL 1: Positive Control A — Formal Group Law & Anomalous O(log p) Attack
    // =========================================================================
    let anom_curves = generate_anomalous_corpus(&anom_bits, s_anom_gen);
    let mut rng_kp = SplitMix64::new(s_kern_pairs);
    let mut rng_at = SplitMix64::new(s_anom_tgt);
    let mut rng_al = SplitMix64::new(s_anom_lifts);

    let mut total_kernel_pairs = 0usize;
    let mut formal_log_additive_ok = 0usize;
    let mut formal_group_law_ok = 0usize;
    let mut iso_log_match_ok = 0usize;
    let mut naive_general_z_non_additive = 0usize;

    let mut anom_smart_verified = 0usize;
    let mut anom_lifts_total = 0usize;
    let mut anom_lifts_invariant = 0usize;
    let mut anom_rho_verified = 0usize;

    let mut p1_log2_n = Vec::new();
    let mut p1_log2_smart_ops = Vec::new();
    let mut p1_log2_smart_ec = Vec::new();
    let mut p1_log2_rho_ops = Vec::new();
    let mut p1_rows_json = Vec::new();
    let mut anom_ctrl_scores = Vec::new();
    let mut anom_ctrl_labels = Vec::new();
    let mut anom_ctrl_pred_bits = Vec::new();

    for (idx, &(curve, g, disc)) in anom_curves.iter().enumerate() {
        let bits = anom_bits[idx];
        let p = curve.p;
        let p_u128 = p as u128;
        let cp4 = CurvePadic::new(p, 4, curve.a as u128, curve.b as u128);
        let p3 = p_u128 * p_u128 * p_u128;

        // 1A: 100 kernel pairs mod p^4 per anomalous curve -> 2,400 total
        let mut curve_add_ok = 0usize;
        for _ in 0..kernel_pairs_per_curve {
            let z1 = (1 + rng_kp.gen_range_u128(p3 - 1)) * p_u128;
            let z2 = (1 + rng_kp.gen_range_u128(p3 - 1)) * p_u128;
            let k1 = cp4.kernel_point_from_z(z1);
            let k2 = cp4.kernel_point_from_z(z2);
            let ksum = cp4.add(k1, k2, None);

            let z1_g = cp4.uniformizer_general_iso(k1);
            let z2_g = cp4.uniformizer_general_iso(k2);
            let zs_g = cp4.uniformizer_general_iso(ksum);

            let f_val = cp4.formal_group_law_general_iso(z1_g, z2_g);
            if zs_g == f_val {
                formal_group_law_ok += 1;
            }
            if zs_g != add_mod_u128(z1_g, z2_g, cp4.modulus) {
                naive_general_z_non_additive += 1;
            }
            let l1 = cp4.formal_log_general_iso(z1_g);
            let l2 = cp4.formal_log_general_iso(z2_g);
            let ls = cp4.formal_log_general_iso(zs_g);
            if ls == add_mod_u128(l1, l2, cp4.modulus) {
                formal_log_additive_ok += 1;
                curve_add_ok += 1;
            }
            if ls == cp4.formal_log_short(ksum, None) {
                iso_log_match_ok += 1;
            }
            total_kernel_pairs += 1;
        }

        // 1B: Live anomalous Smart attack on Q = [k_secret]G
        let k_secret = 2 + rng_at.gen_range(p - 3);
        let q = curve.mul(k_secret, g, None);
        let (cp2, g_lift2, g_val2, lift_shift) = build_noncanonical_lift(curve, g, 2);
        let g_inv2 = inv_mod_u128(g_val2 % p_u128, p_u128).unwrap();

        let t_smart = Instant::now();
        let mut smart_ctr = OpCounter::default();
        let q_lift_canon = cp2.hensel_lift_point(q, q.x as u128);
        let k_rec = padic_formal_log_quotient(&cp2, p, g_lift2, q_lift_canon, Some(&mut smart_ctr)) as u64;
        let smart_ms = t_smart.elapsed().as_secs_f64() * 1e3;
        let smart_ok = k_rec == k_secret && curve.mul(k_rec, g, None) == q;
        assert!(smart_ok, "anomalous Smart attack failed on curve {idx}");
        anom_smart_verified += 1;

        // 1C: 10 distinct random Hensel lifts tilde{Q} per curve -> 240 total
        let mut lifts_ok_here = 0usize;
        for _ in 0..anom_lifts_per_curve {
            let c_rand = 1 + rng_al.gen_range(p - 1);
            let x_l = (q.x as u128) + (c_rand as u128) * p_u128;
            let q_l = cp2.hensel_lift_point(q, x_l);
            let r_l = padic_formal_log_quotient_precomp(&cp2, p, g_inv2, q_l, None) as u64;
            if r_l == k_secret {
                anom_lifts_invariant += 1;
                lifts_ok_here += 1;
            }
            anom_lifts_total += 1;
        }

        // 1D: Anomalous control AUC / MI_bc (50 targets/curve -> 1,200 total)
        for _ in 0..50 {
            let kt = 1 + rng_at.gen_range(p - 1);
            let qt = curve.mul(kt, g, None);
            let ql = cp2.hensel_lift_point(qt, qt.x as u128);
            let r = padic_formal_log_quotient_precomp(&cp2, p, g_inv2, ql, None) as u64;
            assert_eq!(r, kt);
            anom_ctrl_scores.push((r as f64) / (p as f64));
            let lbl = if kt >= p / 2 { 1u8 } else { 0u8 };
            let pb = if r >= p / 2 { 1u8 } else { 0u8 };
            anom_ctrl_labels.push(lbl);
            anom_ctrl_pred_bits.push(pb);
        }

        // 1E: Matched W=16 <-1>-Pollard rho on identical anomalous target
        let rho_res = pollard_rho_w16_neg_fp(curve, g, q, s_anom_rho.wrapping_add(idx as u64 * 1009));
        assert!(rho_res.verified && rho_res.k_rec == k_secret);
        anom_rho_verified += 1;

        let ops_speedup = (rho_res.ops.ops30() as f64) / (smart_ctr.ops30() as f64);
        let ec_speedup = (rho_res.ops.ec_ops as f64) / (smart_ctr.ec_ops as f64);

        p1_log2_n.push((p as f64).log2());
        p1_log2_smart_ops.push((smart_ctr.ops30() as f64).log2());
        p1_log2_smart_ec.push((smart_ctr.ec_ops as f64).log2());
        p1_log2_rho_ops.push((rho_res.ops.ops30() as f64).log2());

        p1_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"cm_disc\":{},\"k_secret\":{},\"lift_shift\":{},\"kernel_add_ok\":{},\"smart_verified\":{},\"lifts_invariant\":{},\"smart_ops30\":{},\"smart_ec_ops\":{},\"smart_wall_ms\":{:.4},\"rho_verified\":{},\"rho_steps\":{},\"rho_ops30\":{},\"rho_wall_ms\":{:.4},\"ops_speedup\":{:.2},\"ec_speedup\":{:.2}}}",
            idx, bits, p, curve.a, curve.b, disc, k_secret, lift_shift, curve_add_ok,
            smart_ok, lifts_ok_here, smart_ctr.ops30(), smart_ctr.ec_ops, smart_ms,
            rho_res.verified, rho_res.steps, rho_res.ops.ops30(), rho_res.wall_ms,
            ops_speedup, ec_speedup
        ));
    }

    let p1_smart_ops_ols = ols_fit(&p1_log2_n, &p1_log2_smart_ops);
    let p1_smart_ec_ols = ols_fit(&p1_log2_n, &p1_log2_smart_ec);
    let p1_rho_ops_ols = ols_fit(&p1_log2_n, &p1_log2_rho_ops);
    let anom_ctrl_auc = roc_auc(&anom_ctrl_scores, &anom_ctrl_labels);
    let anom_ctrl_mi = mi_bc_binary(&anom_ctrl_pred_bits, &anom_ctrl_labels);

    // =========================================================================
    // PANEL 2 & PANEL 3 & PANEL 4: 28 Ordinary Prime-Order Curves (12b..18b)
    // =========================================================================
    let ord_curves = generate_ordinary_corpus(&ord_bits, s_ord_gen);
    let mut rng_ot = SplitMix64::new(s_ord_tgt);
    let mut rng_p3l = SplitMix64::new(s_p3_lifts);
    let mut rng_p3c = SplitMix64::new(s_p3_cold);

    let mut zero_offset_verified = 0usize;
    let mut p2_log2_n = Vec::new();
    let mut p2_log2_zo_ops = Vec::new();
    let mut p2_rows_json = Vec::new();
    let mut zo_ctrl_scores = Vec::new();
    let mut zo_ctrl_labels = Vec::new();
    let mut zo_ctrl_pred_bits = Vec::new();

    // Panel 3 accumulators
    let mut cold_rec_p2 = 0usize;
    let mut cold_rec_p3 = 0usize;
    let mut cold_rec_p4 = 0usize;
    let mut cold_rand_lifts_total = 0usize;
    let mut cold_rand_lifts_rec = 0usize;
    let mut cold_avg_lift_rec = 0usize;
    let mut affine_shifts_total = 0usize;
    let mut affine_shifts_exact = 0usize;
    let mut affine_curves_all_distinct = 0usize;

    let mut cold_scores_p2 = Vec::with_capacity(ord_curves.len() * cold_targets_per_curve);
    let mut cold_labels_p2 = Vec::with_capacity(ord_curves.len() * cold_targets_per_curve);
    let mut cold_pred_bits_p2 = Vec::with_capacity(ord_curves.len() * cold_targets_per_curve);

    let mut cold_scores_d2 = Vec::with_capacity(ord_curves.len() * higher_digit_targets);
    let mut cold_scores_d3 = Vec::with_capacity(ord_curves.len() * higher_digit_targets);
    let mut cold_labels_hi = Vec::with_capacity(ord_curves.len() * higher_digit_targets);
    let mut cold_pred_bits_d2 = Vec::with_capacity(ord_curves.len() * higher_digit_targets);
    let mut cold_pred_bits_d3 = Vec::with_capacity(ord_curves.len() * higher_digit_targets);
    let mut p3_rows_json = Vec::new();

    // Panel 4 accumulators
    let mut p4_cold_rho_verified = 0usize;
    let mut p4_lifted_rho_verified = 0usize;
    let mut p4_lifted_overhead_gt4 = 0usize;
    let mut p4_log2_n = Vec::new();
    let mut p4_log2_cold_rho_ops = Vec::new();
    let mut p4_log2_lifted_rho_ops = Vec::new();
    let mut p4_rows_json = Vec::new();
    let mut p4_ops_ratios = Vec::new();
    let mut p4_wall_ratios = Vec::new();

    for (idx, &(curve, g)) in ord_curves.iter().enumerate() {
        let bits = ord_bits[idx];
        let p = curve.p;
        let n = curve.order;
        let p_u128 = p as u128;

        let k_secret = 2 + rng_ot.gen_range(n - 3);
        let q = curve.mul(k_secret, g, None);

        // Build non-canonical lifts at precision m = 2, 3, 4 (sharing same shift)
        let (cp4, g_lift4, g_val4, shift) = build_noncanonical_lift(curve, g, 4);
        let b_lift = (curve.b as u128) + (shift as u128) * p_u128;
        let cp2 = CurvePadic::new(p, 2, curve.a as u128, b_lift);
        let cp3 = CurvePadic::new(p, 3, curve.a as u128, b_lift);
        let g_lift2 = cp2.hensel_lift_point(g, g.x as u128);

        let g_inv_p = inv_mod_u128(g_val4 % p_u128, p_u128).unwrap();
        let g_inv_p2 = inv_mod_u128(g_val4 % (p_u128 * p_u128), p_u128 * p_u128).unwrap();
        let g_inv_p3 = inv_mod_u128(g_val4 % (p_u128 * p_u128 * p_u128), p_u128 * p_u128 * p_u128).unwrap();

        // ----- PANEL 2: Planted Zero-Offset Lift tilde{Q}_zero = [k]tilde{G} mod p^4 -----
        let t_zo = Instant::now();
        let mut zo_ctr = OpCounter::default();
        let q_zero2 = cp2.mul(k_secret, g_lift2, None);
        let r_zo2 = padic_formal_log_quotient(&cp2, n, g_lift2, q_zero2, Some(&mut zo_ctr)) as u64;
        let zo_ms = t_zo.elapsed().as_secs_f64() * 1e3;
        let k_zo_rec = lift_residue_to_scalar(curve, g, q, r_zo2);
        assert_eq!(k_zo_rec, Some(k_secret), "zero-offset recovery failed on curve {idx}");
        // Also verify at m = 4: exact k_secret == r_zo4 mod p^3!
        let q_zero4 = cp4.mul(k_secret, g_lift4, None);
        let r_zo4 = padic_formal_log_quotient_precomp(&cp4, n, g_inv_p3, q_zero4, None);
        assert_eq!(r_zo4, k_secret as u128);
        zero_offset_verified += 1;

        // Zero-offset control AUC/MI (50 targets/curve -> 1,400 total)
        for _ in 0..50 {
            let kt = 1 + rng_ot.gen_range(n - 1);
            let qz = cp2.mul(kt, g_lift2, None);
            let r = padic_formal_log_quotient_precomp(&cp2, n, g_inv_p, qz, None) as u64;
            assert_eq!(r, kt % p);
            let km = kt % p;
            zo_ctrl_scores.push((r as f64) / (p as f64));
            let lbl = if km >= p / 2 { 1u8 } else { 0u8 };
            let pb = if r >= p / 2 { 1u8 } else { 0u8 };
            zo_ctrl_labels.push(lbl);
            zo_ctrl_pred_bits.push(pb);
        }

        p2_log2_n.push((n as f64).log2());
        p2_log2_zo_ops.push((zo_ctr.ops30() as f64).log2());
        p2_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"a\":{},\"b\":{},\"k_secret\":{},\"lift_shift\":{},\"zo_verified\":true,\"zo_r_p4\":{},\"zo_ops30\":{},\"zo_ec_ops\":{},\"zo_wall_ms\":{:.4}}}",
            idx, bits, p, n, curve.a, curve.b, k_secret, shift, r_zo4, zo_ctr.ops30(), zo_ctr.ec_ops, zo_ms
        ));

        // ----- PANEL 3: Cold Ordinary p-Adic One-Time-Pad & Higher-Precision Audit -----
        let q_canon2 = cp2.hensel_lift_point(q, q.x as u128);
        let q_canon3 = cp3.hensel_lift_point(q, q.x as u128);
        let q_canon4 = cp4.hensel_lift_point(q, q.x as u128);
        let r_cold_p2 = padic_formal_log_quotient_precomp(&cp2, n, g_inv_p, q_canon2, None) as u64;
        let r_cold_p3 = padic_formal_log_quotient_precomp(&cp3, n, g_inv_p2, q_canon3, None);
        let r_cold_p4 = padic_formal_log_quotient_precomp(&cp4, n, g_inv_p3, q_canon4, None);
        let hit_p2 = lift_residue_to_scalar(curve, g, q, r_cold_p2) == Some(k_secret);
        let hit_p3 = r_cold_p3 == (k_secret as u128) || lift_residue_to_scalar(curve, g, q, (r_cold_p3 % p_u128) as u64) == Some(k_secret);
        let hit_p4 = r_cold_p4 == (k_secret as u128) || lift_residue_to_scalar(curve, g, q, (r_cold_p4 % p_u128) as u64) == Some(k_secret);
        if hit_p2 {
            cold_rec_p2 += 1;
        }
        if hit_p3 {
            cold_rec_p3 += 1;
        }
        if hit_p4 {
            cold_rec_p4 += 1;
        }

        // 3A-1: 20 independent random lifts + modular average
        let mut lift_sum = 0u64;
        for _ in 0..ord_lifts_per_curve {
            let c_rand = 1 + rng_p3l.gen_range(p - 1);
            let ql = cp2.hensel_lift_point(q, (q.x as u128) + (c_rand as u128) * p_u128);
            let r = padic_formal_log_quotient_precomp(&cp2, n, g_inv_p, ql, None) as u64;
            if lift_residue_to_scalar(curve, g, q, r) == Some(k_secret) {
                cold_rand_lifts_rec += 1;
            }
            lift_sum = add_mod_u64(lift_sum, r, p);
            cold_rand_lifts_total += 1;
        }
        let avg_r = mul_mod_u64(lift_sum, inv_mod_u64(ord_lifts_per_curve as u64, p).unwrap(), p);
        if lift_residue_to_scalar(curve, g, q, avg_r) == Some(k_secret) {
            cold_avg_lift_rec += 1;
        }

        // 3A-2: Exact affine shift bijection x -> x + c*p (c = 0..19)
        let mut shifted_res = Vec::with_capacity(affine_shifts_per_curve);
        for c_shift in 0..affine_shifts_per_curve {
            let ql = cp2.hensel_lift_point(q, (q.x as u128) + (c_shift as u128) * p_u128);
            let r = padic_formal_log_quotient_precomp(&cp2, n, g_inv_p, ql, None) as u64;
            shifted_res.push(r);
        }
        let delta_r = sub_mod_u64(shifted_res[1], shifted_res[0], p);
        assert_ne!(delta_r, 0, "affine shift delta must be nonzero mod p");
        let mut exact_affine_here = 0usize;
        for (c_shift, &r_val) in shifted_res.iter().enumerate() {
            let expected = add_mod_u64(shifted_res[0], mul_mod_u64(c_shift as u64, delta_r, p), p);
            if r_val == expected {
                exact_affine_here += 1;
                affine_shifts_exact += 1;
            }
            affine_shifts_total += 1;
        }
        let distinct_set: HashSet<u64> = shifted_res.iter().copied().collect();
        let all_distinct = distinct_set.len() == affine_shifts_per_curve;
        if all_distinct {
            affine_curves_all_distinct += 1;
        }

        // 3A-3: 1,000 cold canonically-lifted targets per curve -> 28,000 total
        for t_idx in 0..cold_targets_per_curve {
            let kt = 1 + rng_p3c.gen_range(n - 1);
            let qt = curve.mul(kt, g, None);
            let km = kt % p;
            let lbl = if km >= p / 2 { 1u8 } else { 0u8 };

            if t_idx < higher_digit_targets {
                let ql4 = cp4.hensel_lift_point(qt, qt.x as u128);
                let r4 = padic_formal_log_quotient_precomp(&cp4, n, g_inv_p3, ql4, None);
                let r1 = (r4 % p_u128) as u64;
                let d2 = ((r4 / p_u128) % p_u128) as u64;
                let d3 = ((r4 / (p_u128 * p_u128)) % p_u128) as u64;

                cold_scores_p2.push((r1 as f64) / (p as f64));
                cold_labels_p2.push(lbl);
                cold_pred_bits_p2.push(if r1 >= p / 2 { 1u8 } else { 0u8 });

                cold_scores_d2.push((d2 as f64) / (p as f64));
                cold_scores_d3.push((d3 as f64) / (p as f64));
                cold_labels_hi.push(lbl);
                cold_pred_bits_d2.push(if d2 >= p / 2 { 1u8 } else { 0u8 });
                cold_pred_bits_d3.push(if d3 >= p / 2 { 1u8 } else { 0u8 });
            } else {
                let ql2 = cp2.hensel_lift_point(qt, qt.x as u128);
                let r1 = padic_formal_log_quotient_precomp(&cp2, n, g_inv_p, ql2, None) as u64;
                cold_scores_p2.push((r1 as f64) / (p as f64));
                cold_labels_p2.push(lbl);
                cold_pred_bits_p2.push(if r1 >= p / 2 { 1u8 } else { 0u8 });
            }
        }

        p3_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"k_secret\":{},\"r_cold_p2\":{},\"r_cold_p3\":{},\"r_cold_p4\":{},\"hit_p2\":{},\"hit_p3\":{},\"hit_p4\":{},\"affine_delta\":{},\"affine_exact\":{},\"affine_distinct\":{}}}",
            idx, bits, p, n, k_secret, r_cold_p2, r_cold_p3, r_cold_p4,
            hit_p2, hit_p3, hit_p4, delta_r, exact_affine_here, distinct_set.len()
        ));

        // ----- PANEL 4: Cold F_p Rho vs Lifted E(Z/p^2 Z) Rho (4 seeds/curve -> 112 total) -----
        let mut cold_ops_sum = 0u64;
        let mut cold_steps_sum = 0u64;
        let mut cold_ms_sum = 0.0f64;
        let mut lifted_ops_sum = 0u64;
        let mut lifted_ms_sum = 0.0f64;

        for s_i in 0..rho_seeds_per_curve {
            let rseed = s_p4_rho
                .wrapping_add((idx as u64) * 10_007)
                .wrapping_add((s_i as u64) * 97);
            let res_fp = pollard_rho_w16_neg_fp(curve, g, q, rseed);
            let res_p2 = pollard_rho_w16_neg_padic(curve, g, q, rseed);
            assert!(res_fp.verified && res_fp.k_rec == k_secret);
            assert!(res_p2.verified && res_p2.k_rec == k_secret);
            assert_eq!(res_fp.steps, res_p2.steps);
            p4_cold_rho_verified += 1;
            p4_lifted_rho_verified += 1;

            cold_ops_sum += res_fp.ops.ops30();
            cold_steps_sum += res_fp.steps;
            cold_ms_sum += res_fp.wall_ms;
            lifted_ops_sum += res_p2.ops.ops30();
            lifted_ms_sum += res_p2.wall_ms;
        }

        let cold_mean_ops = (cold_ops_sum as f64) / (rho_seeds_per_curve as f64);
        let lifted_mean_ops = (lifted_ops_sum as f64) / (rho_seeds_per_curve as f64);
        let cold_mean_ms = cold_ms_sum / (rho_seeds_per_curve as f64);
        let lifted_mean_ms = lifted_ms_sum / (rho_seeds_per_curve as f64);
        let ops_overhead = lifted_mean_ops / cold_mean_ops;
        let wall_overhead = lifted_mean_ms / cold_mean_ms.max(1e-9);
        if ops_overhead > 4.0 {
            p4_lifted_overhead_gt4 += 1;
        }
        p4_ops_ratios.push(ops_overhead);
        p4_wall_ratios.push(wall_overhead);

        p4_log2_n.push((n as f64).log2());
        p4_log2_cold_rho_ops.push(cold_mean_ops.log2());
        p4_log2_lifted_rho_ops.push(lifted_mean_ops.log2());

        p4_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"mean_steps\":{:.2},\"cold_rho_ops30\":{:.2},\"lifted_rho_ops30\":{:.2},\"ops_overhead\":{:.3},\"cold_rho_ms\":{:.4},\"lifted_rho_ms\":{:.4},\"wall_overhead\":{:.3}}}",
            idx, bits, p, n, (cold_steps_sum as f64) / (rho_seeds_per_curve as f64),
            cold_mean_ops, lifted_mean_ops, ops_overhead,
            cold_mean_ms, lifted_mean_ms, wall_overhead
        ));
    }

    let p2_zo_ops_ols = ols_fit(&p2_log2_n, &p2_log2_zo_ops);
    let zo_ctrl_auc = roc_auc(&zo_ctrl_scores, &zo_ctrl_labels);
    let zo_ctrl_mi = mi_bc_binary(&zo_ctrl_pred_bits, &zo_ctrl_labels);

    let cold_auc_p2 = roc_auc(&cold_scores_p2, &cold_labels_p2);
    let cold_mi_p2 = mi_bc_binary(&cold_pred_bits_p2, &cold_labels_p2);
    let cold_auc_d2 = roc_auc(&cold_scores_d2, &cold_labels_hi);
    let cold_mi_d2 = mi_bc_binary(&cold_pred_bits_d2, &cold_labels_hi);
    let cold_auc_d3 = roc_auc(&cold_scores_d3, &cold_labels_hi);
    let cold_mi_d3 = mi_bc_binary(&cold_pred_bits_d3, &cold_labels_hi);

    let p4_cold_rho_ols = ols_fit(&p4_log2_n, &p4_log2_cold_rho_ops);
    let p4_lifted_rho_ols = ols_fit(&p4_log2_n, &p4_log2_lifted_rho_ops);
    let mean_ops_overhead = p4_ops_ratios.iter().sum::<f64>() / (p4_ops_ratios.len() as f64);
    let min_ops_overhead = p4_ops_ratios.iter().copied().fold(f64::INFINITY, f64::min);
    let mean_wall_overhead = p4_wall_ratios.iter().sum::<f64>() / (p4_wall_ratios.len() as f64);

    // High-bit (24..26b) anomalous speedup summary
    let max_anom_speedup_24_26: f64 = p1_log2_rho_ops[21..]
        .iter()
        .zip(p1_log2_smart_ops[21..].iter())
        .map(|(r, s)| 2.0f64.powf(r - s))
        .fold(0.0f64, f64::max);
    let mean_anom_speedup_24_26: f64 = p1_log2_rho_ops[21..]
        .iter()
        .zip(p1_log2_smart_ops[21..].iter())
        .map(|(r, s)| 2.0f64.powf(r - s))
        .sum::<f64>()
        / 3.0;

    let total_wall_s = wall_start.elapsed().as_secs_f64();

    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-FORMAL-GROUP-P-ADIC-FILTRATION-HENSEL-20261225\",\n",
            "  \"expspec_id\": \"EXP-PFGH-001\",\n",
            "  \"total_wall_s\": {:.4},\n",
            "  \"panel1_summary\": {{\n",
            "    \"total_anomalous_curves\": {},\n",
            "    \"total_kernel_pairs\": {},\n",
            "    \"formal_log_additive_ok\": {},\n",
            "    \"formal_group_law_ok\": {},\n",
            "    \"iso_log_match_ok\": {},\n",
            "    \"naive_general_z_non_additive\": {},\n",
            "    \"smart_verified\": {},\n",
            "    \"lifts_total\": {},\n",
            "    \"lifts_invariant\": {},\n",
            "    \"rho_verified\": {},\n",
            "    \"smart_ops30_ols\": {},\n",
            "    \"smart_ec_ops_ols\": {},\n",
            "    \"rho_ops30_ols\": {},\n",
            "    \"mean_speedup_24_26b\": {:.2},\n",
            "    \"max_speedup_24_26b\": {:.2},\n",
            "    \"control_auc\": {:.6},\n",
            "    \"control_mi_bc\": {:.6}\n",
            "  }},\n",
            "  \"panel2_summary\": {{\n",
            "    \"total_ordinary_curves\": {},\n",
            "    \"zero_offset_verified\": {},\n",
            "    \"zero_offset_ops30_ols\": {},\n",
            "    \"control_auc\": {:.6},\n",
            "    \"control_mi_bc\": {:.6}\n",
            "  }},\n",
            "  \"panel3_summary\": {{\n",
            "    \"total_ordinary_curves\": {},\n",
            "    \"cold_rec_p2\": {},\n",
            "    \"cold_rec_p3\": {},\n",
            "    \"cold_rec_p4\": {},\n",
            "    \"cold_rand_lifts_total\": {},\n",
            "    \"cold_rand_lifts_rec\": {},\n",
            "    \"cold_avg_lift_rec\": {},\n",
            "    \"affine_shifts_total\": {},\n",
            "    \"affine_shifts_exact\": {},\n",
            "    \"affine_curves_all_distinct\": {},\n",
            "    \"cold_targets_total\": {},\n",
            "    \"cold_auc_p2\": {:.6},\n",
            "    \"cold_mi_bc_p2\": {:.6},\n",
            "    \"higher_digit_targets_total\": {},\n",
            "    \"cold_auc_d2\": {:.6},\n",
            "    \"cold_mi_bc_d2\": {:.6},\n",
            "    \"cold_auc_d3\": {:.6},\n",
            "    \"cold_mi_bc_d3\": {:.6}\n",
            "  }},\n",
            "  \"panel4_summary\": {{\n",
            "    \"total_ordinary_curves\": {},\n",
            "    \"rho_seeds_per_curve\": {},\n",
            "    \"cold_rho_verified\": {},\n",
            "    \"lifted_rho_verified\": {},\n",
            "    \"lifted_overhead_gt4_curves\": {},\n",
            "    \"min_ops_overhead\": {:.4},\n",
            "    \"mean_ops_overhead\": {:.4},\n",
            "    \"mean_wall_overhead\": {:.4},\n",
            "    \"cold_rho_ops30_ols\": {},\n",
            "    \"lifted_rho_ops30_ols\": {}\n",
            "  }},\n",
            "  \"panel1_rows\": [\n    {}\n  ],\n",
            "  \"panel2_rows\": [\n    {}\n  ],\n",
            "  \"panel3_rows\": [\n    {}\n  ],\n",
            "  \"panel4_rows\": [\n    {}\n  ]\n",
            "}}\n"
        ),
        total_wall_s,
        anom_curves.len(),
        total_kernel_pairs,
        formal_log_additive_ok,
        formal_group_law_ok,
        iso_log_match_ok,
        naive_general_z_non_additive,
        anom_smart_verified,
        anom_lifts_total,
        anom_lifts_invariant,
        anom_rho_verified,
        fmt_ols(p1_smart_ops_ols),
        fmt_ols(p1_smart_ec_ols),
        fmt_ols(p1_rho_ops_ols),
        mean_anom_speedup_24_26,
        max_anom_speedup_24_26,
        anom_ctrl_auc,
        anom_ctrl_mi,
        ord_curves.len(),
        zero_offset_verified,
        fmt_ols(p2_zo_ops_ols),
        zo_ctrl_auc,
        zo_ctrl_mi,
        ord_curves.len(),
        cold_rec_p2,
        cold_rec_p3,
        cold_rec_p4,
        cold_rand_lifts_total,
        cold_rand_lifts_rec,
        cold_avg_lift_rec,
        affine_shifts_total,
        affine_shifts_exact,
        affine_curves_all_distinct,
        cold_scores_p2.len(),
        cold_auc_p2,
        cold_mi_p2,
        cold_scores_d2.len(),
        cold_auc_d2,
        cold_mi_d2,
        cold_auc_d3,
        cold_mi_d3,
        ord_curves.len(),
        rho_seeds_per_curve,
        p4_cold_rho_verified,
        p4_lifted_rho_verified,
        p4_lifted_overhead_gt4,
        min_ops_overhead,
        mean_ops_overhead,
        mean_wall_overhead,
        fmt_ols(p4_cold_rho_ols),
        fmt_ols(p4_lifted_rho_ols),
        p1_rows_json.join(",\n    "),
        p2_rows_json.join(",\n    "),
        p3_rows_json.join(",\n    "),
        p4_rows_json.join(",\n    "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results.json");

    eprintln!(
        "[Wave 86B] done in {:.3}s | P1 anom {}/{} (add {}/{}, lifts {}/{}, slope {:.4}, 24-26b speedup {:.1}x) | P2 zero-off {}/{} (slope {:.4}) | P3 cold {}/{}/{} (affine {}/{}, AUC {:.5}, MI_bc {:.6}) | P4 rho {}/{} (lifted overhead {:.2}x, slope {:.4})",
        total_wall_s,
        anom_smart_verified, anom_curves.len(),
        formal_log_additive_ok, total_kernel_pairs,
        anom_lifts_invariant, anom_lifts_total,
        p1_smart_ops_ols.slope, mean_anom_speedup_24_26,
        zero_offset_verified, ord_curves.len(),
        p2_zo_ops_ols.slope,
        cold_rec_p2, cold_rec_p3, cold_rec_p4,
        affine_shifts_exact, affine_shifts_total,
        cold_auc_p2, cold_mi_p2,
        p4_cold_rho_verified, p4_lifted_rho_verified,
        mean_ops_overhead, p4_cold_rho_ols.slope
    );
}
