#![forbid(unsafe_code)]

use prime_pade_lattes::{
    eisenstein_norm, exact_min_eisenstein_norm, generate_generic_prime_order_curve,
    generate_j0_prime_order_curve, generate_lattes_pairs, pade_reconstruct_linear,
    pollard_rho_w16, rational_matches, Curve, CurveInterpPrecomp, SplitMix64,
};
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::time::Instant;

// Minimal zero-dep JSON extraction helpers for our frozen SEEDS.json schema.
fn extract_u64(json: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + pat.len()..];
    let colon = rest.find(':').unwrap();
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().unwrap()
}

fn extract_u64_array(json: &str, key: &str) -> Vec<u64> {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + pat.len()..];
    let lb = rest.find('[').unwrap();
    let rb = rest[lb..].find(']').unwrap() + lb;
    let body = &rest[lb + 1..rb];
    body.split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().unwrap())
        .collect()
}

fn extract_i64_pairs(json: &str, key: &str) -> Vec<(i64, i64)> {
    let pat = format!("\"{key}\"");
    let pos = json.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + pat.len()..];
    let lb = rest.find('[').unwrap();
    // Find matching closing bracket for nested array [[a,b], ...]
    let mut depth = 0i32;
    let mut rb = lb;
    for (idx, ch) in rest[lb..].char_indices() {
        match ch {
            '[' => depth += 1,
            ']' => {
                depth -= 1;
                if depth == 0 {
                    rb = lb + idx;
                    break;
                }
            }
            _ => {}
        }
    }
    let body = &rest[lb + 1..rb];
    let mut out = Vec::new();
    let mut cur = body;
    while let Some(s) = cur.find('[') {
        let e = cur[s..].find(']').unwrap() + s;
        let inner = &cur[s + 1..e];
        let parts: Vec<i64> = inner
            .split(',')
            .map(|x| x.trim().parse::<i64>().unwrap())
            .collect();
        assert_eq!(parts.len(), 2);
        out.push((parts[0], parts[1]));
        cur = &cur[e + 1..];
    }
    out
}

fn mean(vals: &[f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.iter().sum::<f64>() / (vals.len() as f64)
}

fn std_dev(vals: &[f64]) -> f64 {
    if vals.len() <= 1 {
        return 0.0;
    }
    let m = mean(vals);
    let var = vals.iter().map(|&v| (v - m) * (v - m)).sum::<f64>() / ((vals.len() - 1) as f64);
    var.sqrt()
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let mx = mean(xs);
    let my = mean(ys);
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den == 0.0 {
        0.0
    } else {
        num / den
    }
}

fn main() {
    let t0 = Instant::now();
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
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let seeds_txt = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let s_p1_pc1 = extract_u64(&seeds_txt, "panel1_pc1_curves");
    let s_p1_pc2 = extract_u64(&seeds_txt, "panel1_pc2_j0_curves");
    let s_p2a_gen = extract_u64(&seeds_txt, "panel2a_generic_curves");
    let s_p2a_j0 = extract_u64(&seeds_txt, "panel2a_j0_curves");
    let s_p2a_tgt = extract_u64(&seeds_txt, "panel2a_targets");
    let s_p2a_null = extract_u64(&seeds_txt, "panel2a_null_perms");
    let s_p2b_curves = extract_u64(&seeds_txt, "panel2b_curves");
    let s_p2b_tgt = extract_u64(&seeds_txt, "panel2b_targets");
    let s_p2b_rho = extract_u64(&seeds_txt, "panel2b_rho_walks");

    let p1_pc1_bits: Vec<u32> = extract_u64_array(&seeds_txt, "panel1_pc1_bit_schedule")
        .into_iter()
        .map(|x| x as u32)
        .collect();
    let p1_pc1_scalars = extract_u64_array(&seeds_txt, "panel1_pc1_scalars");
    let p1_pc2_bits: Vec<u32> = extract_u64_array(&seeds_txt, "panel1_pc2_bit_schedule")
        .into_iter()
        .map(|x| x as u32)
        .collect();
    let p1_pc2_cm_pairs = extract_i64_pairs(&seeds_txt, "panel1_pc2_cm_pairs");
    let p1_heldout = extract_u64(&seeds_txt, "panel1_heldout_pairs") as usize;

    let p2a_gen_bits: Vec<u32> = extract_u64_array(&seeds_txt, "panel2a_generic_bit_schedule")
        .into_iter()
        .map(|x| x as u32)
        .collect();
    let p2a_j0_bits: Vec<u32> = extract_u64_array(&seeds_txt, "panel2a_j0_bit_schedule")
        .into_iter()
        .map(|x| x as u32)
        .collect();
    let p2a_targets_per_curve = extract_u64(&seeds_txt, "panel2a_targets_per_curve") as usize;
    let p2a_nulls_per_curve = extract_u64(&seeds_txt, "panel2a_null_perms_per_curve") as usize;

    let p2b_gen_bits: Vec<u32> = extract_u64_array(&seeds_txt, "panel2b_generic_bit_schedule")
        .into_iter()
        .map(|x| x as u32)
        .collect();
    let p2b_j0_bits: Vec<u32> = extract_u64_array(&seeds_txt, "panel2b_j0_bit_schedule")
        .into_iter()
        .map(|x| x as u32)
        .collect();
    let p2b_targets_per_curve = extract_u64(&seeds_txt, "panel2b_targets_per_curve") as usize;
    let p2b_degrees: Vec<usize> = extract_u64_array(&seeds_txt, "panel2b_pade_degrees")
        .into_iter()
        .map(|x| x as usize)
        .collect();
    let p2b_heldout = extract_u64(&seeds_txt, "panel2b_heldout_pairs") as usize;
    let p2b_rho_width = extract_u64(&seeds_txt, "panel2b_rho_walk_width") as usize;

    // ========================================================================
    // PANEL 1 — Positive Controls (PC1 Small-k Lattes & PC2 j=0 CM Endomorphisms)
    // ========================================================================
    let t_p1 = Instant::now();
    let mut rng_pc1 = SplitMix64::new(s_p1_pc1);
    let mut pc1_rows = Vec::new();
    let mut pc1_exact_recoveries = 0usize;
    let mut pc1_k_recoveries = 0usize;
    let mut pc1_heldout_hits = 0usize;
    let mut pc1_heldout_total = 0usize;
    let mut pc1_underdeg_false_pos = 0usize;

    for (cid, &bits) in p1_pc1_bits.iter().enumerate() {
        let curve = generate_generic_prime_order_curve(bits, &mut rng_pc1);
        for &k in &p1_pc1_scalars {
            let q_pt = curve.scalar_mul(k, curve.gen);
            let d = (k * k) as usize;
            let m_train = 2 * d + 2;
            let all_pairs = generate_lattes_pairs(&curve, q_pt, 1, m_train + p1_heldout);
            let train = &all_pairs[..m_train];
            let heldout = &all_pairs[m_train..];

            let fit = pade_reconstruct_linear(train, d, curve.p);
            let (deg_u, deg_v, exact_ok, k_rec) = if let Some(ref f) = fit {
                let du = f.deg_u.unwrap_or(0);
                let dv = f.deg_v.unwrap_or(0);
                let exact = f.valid_denominator && du == d && dv == d - 1;
                let kr = ((du as f64).sqrt().round()) as u64;
                let kr_ok = exact && kr * kr == du as u64 && kr == k;
                (du, dv, exact, if kr_ok { kr } else { 0 })
            } else {
                (0, 0, false, 0)
            };
            if exact_ok {
                pc1_exact_recoveries += 1;
            }
            if k_rec == k {
                pc1_k_recoveries += 1;
            }
            let hits = if let Some(ref f) = fit {
                heldout
                    .iter()
                    .filter(|&&(x, z)| rational_matches(&f.u, &f.v, x, z, curve.p))
                    .count()
            } else {
                0
            };
            pc1_heldout_hits += hits;
            pc1_heldout_total += heldout.len();

            // Under-degree sharpness check: D = k^2 - 1, M = 2*(k^2 - 1) + 2
            let d_under = d - 1;
            let under_fit = pade_reconstruct_linear(&train[..2 * d_under + 2], d_under, curve.p);
            if under_fit.is_some() {
                pc1_underdeg_false_pos += 1;
            }

            pc1_rows.push(format!(
                "{{\"curve_idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"k\":{},\"target_deg\":{},\"deg_u\":{},\"deg_v\":{},\"exact_ok\":{},\"k_recovered\":{},\"heldout_hits\":{},\"heldout_total\":{},\"underdeg_kernel\":{}}}",
                cid, bits, curve.p, curve.order, k, d, deg_u, deg_v, exact_ok, k_rec, hits, heldout.len(), under_fit.is_some()
            ));
        }
    }

    let mut rng_pc2 = SplitMix64::new(s_p1_pc2);
    let mut pc2_rows = Vec::new();
    let mut pc2_exact_recoveries = 0usize;
    let mut pc2_heldout_hits = 0usize;
    let mut pc2_heldout_total = 0usize;
    let mut pc2_min_k_over_sqrt_n = f64::INFINITY;
    let mut pc2_min_k_over_n = f64::INFINITY;

    for (cid, &bits) in p1_pc2_bits.iter().enumerate() {
        let curve = generate_j0_prime_order_curve(bits, &mut rng_pc2);
        let lam = curve.cm_lambda.unwrap();
        let n = curve.order;
        let sqrt_n = (n as f64).sqrt();
        for &(a, b) in &p1_pc2_cm_pairs {
            let norm = eisenstein_norm(a as i128, b as i128) as usize;
            let k = ((a as i128 + (b as i128) * (lam as i128)).rem_euclid(n as i128)) as u64;
            let k_eff = k.min(n - k);
            pc2_min_k_over_sqrt_n = pc2_min_k_over_sqrt_n.min((k_eff as f64) / sqrt_n);
            pc2_min_k_over_n = pc2_min_k_over_n.min((k_eff as f64) / (n as f64));

            let q_pt = curve.scalar_mul(k, curve.gen);
            let m_train = 2 * norm + 2;
            let all_pairs = generate_lattes_pairs(&curve, q_pt, 1, m_train + p1_heldout);
            let train = &all_pairs[..m_train];
            let heldout = &all_pairs[m_train..];

            let fit = pade_reconstruct_linear(train, norm, curve.p);
            let (deg_u, deg_v, exact_ok) = if let Some(ref f) = fit {
                let du = f.deg_u.unwrap_or(0);
                let dv = f.deg_v.unwrap_or(0);
                (du, dv, f.valid_denominator && du == norm && dv == norm - 1)
            } else {
                (0, 0, false)
            };
            if exact_ok {
                pc2_exact_recoveries += 1;
            }
            let hits = if let Some(ref f) = fit {
                heldout
                    .iter()
                    .filter(|&&(x, z)| rational_matches(&f.u, &f.v, x, z, curve.p))
                    .count()
            } else {
                0
            };
            pc2_heldout_hits += hits;
            pc2_heldout_total += heldout.len();

            pc2_rows.push(format!(
                "{{\"curve_idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"a\":{},\"b\":{},\"cm_norm\":{},\"k\":{},\"k_eff\":{},\"k_eff_over_sqrt_n\":{:.4},\"deg_u\":{},\"deg_v\":{},\"exact_ok\":{},\"heldout_hits\":{},\"heldout_total\":{}}}",
                cid, bits, curve.p, curve.order, a, b, norm, k, k_eff, (k_eff as f64) / sqrt_n, deg_u, deg_v, exact_ok, hits, heldout.len()
            ));
        }
    }
    let p1_wall_s = t_p1.elapsed().as_secs_f64();

    // ========================================================================
    // PANEL 2A — Exhaustive Minimal Rational-Degree D_min(k) Census (10..12b)
    // ========================================================================
    let t_p2a = Instant::now();
    let mut rng_p2a_gen = SplitMix64::new(s_p2a_gen);
    let mut rng_p2a_j0 = SplitMix64::new(s_p2a_j0);
    let mut rng_p2a_tgt = SplitMix64::new(s_p2a_tgt);
    let mut rng_p2a_null = SplitMix64::new(s_p2a_null);

    let mut p2a_curve_rows = Vec::new();
    let mut p2a_gen_ratios = Vec::new();
    let mut p2a_gen_full_scalar_ratios = Vec::new();
    let mut p2a_gen_small_scalar_count = 0usize;
    let mut p2a_gen_small_scalar_exact_k2 = 0usize;
    let mut p2a_gen_null_ratios = Vec::new();
    let mut p2a_gen_log_n = Vec::new();
    let mut p2a_gen_log_d = Vec::new();
    let mut p2a_gen_below_sqrt_n = 0usize;
    let mut p2a_gen_witness_ok = 0usize;
    let mut p2a_gen_total = 0usize;

    let mut p2a_j0_ratios = Vec::new();
    let mut p2a_j0_null_ratios = Vec::new();
    let mut p2a_j0_log_n = Vec::new();
    let mut p2a_j0_log_d = Vec::new();
    let mut p2a_j0_below_sqrt_n = 0usize;
    let mut p2a_j0_incircle_total = 0usize;
    let mut p2a_j0_incircle_exact_eq = 0usize;
    let mut p2a_j0_witness_ok = 0usize;
    let mut p2a_j0_total = 0usize;

    let mut run_p2a_curve = |family: &str,
                             cid: usize,
                             bits: u32,
                             curve: &Curve,
                             rng_tgt: &mut SplitMix64,
                             rng_null: &mut SplitMix64| {
        let pre = CurveInterpPrecomp::build(curve);
        let m = pre.m;
        let ceiling = (curve.order - 1) as f64 / 4.0;
        let sqrt_n = (curve.order as f64).sqrt();

        let mut d_vals = Vec::with_capacity(p2a_targets_per_curve);
        let mut r_vals = Vec::with_capacity(p2a_targets_per_curve);
        let mut full_r_vals = Vec::with_capacity(p2a_targets_per_curve);
        let mut c_small_k = 0usize;
        let mut c_small_k_eq = 0usize;
        let mut null_r_vals = Vec::with_capacity(p2a_nulls_per_curve);
        let mut norm_ratios = Vec::with_capacity(p2a_targets_per_curve);
        let mut c_incircle = 0usize;
        let mut c_incircle_eq = 0usize;
        let mut c_below_sqrt = 0usize;
        let mut c_witness_ok = 0usize;

        for _ in 0..p2a_targets_per_curve {
            let k = 1 + rng_tgt.gen_range(curve.order - 1);
            let k_eff = k.min(curve.order - k);
            let q_pt = curve.scalar_mul(k, curve.gen);
            let pairs = generate_lattes_pairs(curve, q_pt, 1, m);
            let zs: Vec<u64> = pairs.iter().map(|&(_, z)| z).collect();
            let (d_min, ok) = pre.exact_min_rational_degree(&zs, true);
            if ok {
                c_witness_ok += 1;
            }
            let ratio = (d_min as f64) / ceiling;
            d_vals.push(d_min as f64);
            r_vals.push(ratio);
            if ((k_eff as u128) * (k_eff as u128)) < ((curve.order - 1) / 4) as u128 {
                c_small_k += 1;
                if (d_min as u128) == (k_eff as u128) * (k_eff as u128) {
                    c_small_k_eq += 1;
                }
            } else {
                full_r_vals.push(ratio);
            }
            if (d_min as f64) < sqrt_n {
                c_below_sqrt += 1;
            }
            if let Some(lam) = curve.cm_lambda {
                let (_, _, nm) = exact_min_eisenstein_norm(k, lam, curve.order);
                norm_ratios.push((nm as f64) / ceiling);
                if (nm as f64) < ceiling {
                    c_incircle += 1;
                    if d_min as u64 == nm {
                        c_incircle_eq += 1;
                    }
                }
            }
        }

        // Matched random_involution_function_null: random permutations of the m curve abscissas
        for _ in 0..p2a_nulls_per_curve {
            let mut perm = pre.xs.clone();
            rng_null.shuffle(&mut perm);
            let (d_null, ok) = pre.exact_min_rational_degree(&perm, false);
            assert!(ok);
            null_r_vals.push((d_null as f64) / ceiling);
        }

        let m_d = mean(&d_vals);
        let m_r = mean(&r_vals);
        let sd_r = std_dev(&r_vals);
        let m_nr = mean(&null_r_vals);
        let sd_nr = std_dev(&null_r_vals);
        let min_d = d_vals.iter().cloned().fold(f64::INFINITY, f64::min) as usize;
        let max_d = d_vals.iter().cloned().fold(0.0f64, f64::max) as usize;
        let se = (sd_r * sd_r / (r_vals.len() as f64)
            + sd_nr * sd_nr / (null_r_vals.len() as f64))
            .sqrt();
        let z_stat = if se > 1e-12 { (m_r - m_nr) / se } else { 0.0 };

        if family == "generic" {
            p2a_gen_ratios.extend_from_slice(&r_vals);
            p2a_gen_full_scalar_ratios.extend_from_slice(&full_r_vals);
            p2a_gen_small_scalar_count += c_small_k;
            p2a_gen_small_scalar_exact_k2 += c_small_k_eq;
            p2a_gen_null_ratios.extend_from_slice(&null_r_vals);
            for &dv in &d_vals {
                p2a_gen_log_n.push((curve.order as f64).ln());
                p2a_gen_log_d.push(dv.max(1.0).ln());
            }
            p2a_gen_below_sqrt_n += c_below_sqrt;
            p2a_gen_witness_ok += c_witness_ok;
            p2a_gen_total += d_vals.len();
        } else {
            p2a_j0_ratios.extend_from_slice(&r_vals);
            p2a_j0_null_ratios.extend_from_slice(&null_r_vals);
            for &dv in &d_vals {
                p2a_j0_log_n.push((curve.order as f64).ln());
                p2a_j0_log_d.push(dv.max(1.0).ln());
            }
            p2a_j0_below_sqrt_n += c_below_sqrt;
            p2a_j0_incircle_total += c_incircle;
            p2a_j0_incircle_exact_eq += c_incircle_eq;
            p2a_j0_witness_ok += c_witness_ok;
            p2a_j0_total += d_vals.len();
        }

        let mean_cm_norm_ratio = if norm_ratios.is_empty() {
            0.0
        } else {
            mean(&norm_ratios)
        };

        p2a_curve_rows.push(format!(
            "{{\"family\":\"{}\",\"curve_idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"m\":{},\"ceiling\":{:.2},\"n_targets\":{},\"min_d_min\":{},\"max_d_min\":{},\"mean_d_min\":{:.3},\"mean_ratio\":{:.5},\"std_ratio\":{:.5},\"null_mean_ratio\":{:.5},\"null_std_ratio\":{:.5},\"z_vs_null\":{:.4},\"below_sqrt_n\":{},\"witness_ok\":{},\"cm_incircle_total\":{},\"cm_incircle_exact_eq\":{},\"mean_cm_norm_ratio\":{:.5}}}",
            family, cid, bits, curve.p, curve.order, m, ceiling, d_vals.len(), min_d, max_d, m_d, m_r, sd_r, m_nr, sd_nr, z_stat, c_below_sqrt, c_witness_ok, c_incircle, c_incircle_eq, mean_cm_norm_ratio
        ));
    };

    for (cid, &bits) in p2a_gen_bits.iter().enumerate() {
        let curve = generate_generic_prime_order_curve(bits, &mut rng_p2a_gen);
        run_p2a_curve(
            "generic",
            cid,
            bits,
            &curve,
            &mut rng_p2a_tgt,
            &mut rng_p2a_null,
        );
    }
    for (cid, &bits) in p2a_j0_bits.iter().enumerate() {
        let curve = generate_j0_prime_order_curve(bits, &mut rng_p2a_j0);
        run_p2a_curve("j0", cid, bits, &curve, &mut rng_p2a_tgt, &mut rng_p2a_null);
    }

    let p2a_gen_mean_r = mean(&p2a_gen_ratios);
    let p2a_gen_sd_r = std_dev(&p2a_gen_ratios);
    let p2a_gen_null_mean_r = mean(&p2a_gen_null_ratios);
    let p2a_gen_null_sd_r = std_dev(&p2a_gen_null_ratios);
    let p2a_gen_se = (p2a_gen_sd_r * p2a_gen_sd_r / (p2a_gen_ratios.len() as f64)
        + p2a_gen_null_sd_r * p2a_gen_null_sd_r / (p2a_gen_null_ratios.len() as f64))
        .sqrt();
    let p2a_gen_z = if p2a_gen_se > 1e-12 {
        (p2a_gen_mean_r - p2a_gen_null_mean_r) / p2a_gen_se
    } else {
        0.0
    };
    let p2a_gen_full_mean_r = mean(&p2a_gen_full_scalar_ratios);
    let p2a_gen_full_sd_r = std_dev(&p2a_gen_full_scalar_ratios);
    let p2a_gen_full_se = (p2a_gen_full_sd_r * p2a_gen_full_sd_r
        / (p2a_gen_full_scalar_ratios.len() as f64)
        + p2a_gen_null_sd_r * p2a_gen_null_sd_r / (p2a_gen_null_ratios.len() as f64))
        .sqrt();
    let p2a_gen_full_z = if p2a_gen_full_se > 1e-12 {
        (p2a_gen_full_mean_r - p2a_gen_null_mean_r) / p2a_gen_full_se
    } else {
        0.0
    };
    let p2a_gen_slope = ols_slope(&p2a_gen_log_n, &p2a_gen_log_d);

    let p2a_j0_mean_r = mean(&p2a_j0_ratios);
    let p2a_j0_sd_r = std_dev(&p2a_j0_ratios);
    let p2a_j0_null_mean_r = mean(&p2a_j0_null_ratios);
    let p2a_j0_slope = ols_slope(&p2a_j0_log_n, &p2a_j0_log_d);
    let p2a_wall_s = t_p2a.elapsed().as_secs_f64();

    // ========================================================================
    // PANEL 2B — Bounded-Degree Pade Held-Out Prediction & W=16 Pollard Rho (14..18b)
    // ========================================================================
    let t_p2b = Instant::now();
    let mut rng_p2b_curves = SplitMix64::new(s_p2b_curves);
    let mut rng_p2b_tgt = SplitMix64::new(s_p2b_tgt);

    let mut p2b_curves: Vec<(&str, u32, Curve)> = Vec::new();
    for &bits in &p2b_gen_bits {
        p2b_curves.push((
            "generic",
            bits,
            generate_generic_prime_order_curve(bits, &mut rng_p2b_curves),
        ));
    }
    for &bits in &p2b_j0_bits {
        p2b_curves.push((
            "j0",
            bits,
            generate_j0_prime_order_curve(bits, &mut rng_p2b_curves),
        ));
    }

    let max_d = *p2b_degrees.iter().max().unwrap();
    let max_needed_pairs = 2 * max_d + 1 + p2b_heldout;

    // Aggregators by degree D and by bit-length
    let mut deg_hits: BTreeMap<usize, usize> = BTreeMap::new();
    let mut deg_evals: BTreeMap<usize, usize> = BTreeMap::new();
    let mut deg_expected: BTreeMap<usize, f64> = BTreeMap::new();
    let mut deg_overdet_hits: BTreeMap<usize, usize> = BTreeMap::new();
    let mut deg_fits: BTreeMap<usize, usize> = BTreeMap::new();
    let mut deg_full_recoveries: BTreeMap<usize, usize> = BTreeMap::new();

    let mut rho_by_bits: BTreeMap<u32, Vec<(u64, u64, f64)>> = BTreeMap::new();
    let mut p2b_total_hits = 0usize;
    let mut p2b_total_evals = 0usize;
    let mut p2b_total_expected = 0.0f64;
    let mut p2b_nonfull_hits = 0usize;
    let mut p2b_nonfull_evals = 0usize;
    let mut p2b_nonfull_expected = 0.0f64;
    let mut p2b_gen_hits = 0usize;
    let mut p2b_gen_evals = 0usize;
    let mut p2b_gen_expected = 0.0f64;
    let mut p2b_full_recovery_rows = Vec::new();
    let mut p2b_total_fits = 0usize;
    let mut p2b_total_full_recoveries = 0usize;
    let mut p2b_rho_solves = 0usize;
    let mut p2b_rho_verified = 0usize;
    let mut p2b_rho_restarts = 0u64;
    let mut p2b_rho_s_all = Vec::new();

    for (cid, &(family, bits, ref curve)) in p2b_curves.iter().enumerate() {
        let inv_p = 1.0 / (curve.p as f64);
        let sqrt_n = (curve.order as f64).sqrt();

        for tid in 0..p2b_targets_per_curve {
            let k = 1 + rng_p2b_tgt.gen_range(curve.order - 1);
            let k_eff = k.min(curve.order - k);
            let cm_norm_opt = curve
                .cm_lambda
                .map(|lam| exact_min_eisenstein_norm(k, lam, curve.order).2);
            let q_pt = curve.scalar_mul(k, curve.gen);
            let pairs = generate_lattes_pairs(curve, q_pt, 1, max_needed_pairs);

            for &d in &p2b_degrees {
                let m_fit = 2 * d + 1;
                let train = &pairs[..m_fit];
                let heldout = &pairs[m_fit..m_fit + p2b_heldout];
                let fit = pade_reconstruct_linear(train, d, curve.p)
                    .expect("2D+1 equations in 2D+2 unknowns always has nontrivial kernel");

                let mut hits = 0usize;
                let mut overdet_hit = false;
                if fit.valid_denominator {
                    for (idx, &(x, z)) in heldout.iter().enumerate() {
                        if rational_matches(&fit.u, &fit.v, x, z, curve.p) {
                            hits += 1;
                            if idx == 0 {
                                overdet_hit = true;
                            }
                        }
                    }
                }
                let full_rec = hits == heldout.len();
                let exp_hits = (heldout.len() as f64) * inv_p;

                *deg_hits.entry(d).or_insert(0) += hits;
                *deg_evals.entry(d).or_insert(0) += heldout.len();
                *deg_expected.entry(d).or_insert(0.0) += exp_hits;
                if overdet_hit {
                    *deg_overdet_hits.entry(d).or_insert(0) += 1;
                }
                *deg_fits.entry(d).or_insert(0) += 1;
                if full_rec {
                    *deg_full_recoveries.entry(d).or_insert(0) += 1;
                    p2b_full_recovery_rows.push(format!(
                        "{{\"family\":\"{}\",\"bits\":{},\"p\":{},\"order\":{},\"k\":{},\"k_eff\":{},\"cm_norm\":{},\"degree\":{},\"deg_u\":{},\"deg_v\":{},\"hits\":{}}}",
                        family, bits, curve.p, curve.order, k, k_eff, cm_norm_opt.unwrap_or(0), d, fit.deg_u.unwrap_or(0), fit.deg_v.unwrap_or(0), hits
                    ));
                } else {
                    p2b_nonfull_hits += hits;
                    p2b_nonfull_evals += heldout.len();
                    p2b_nonfull_expected += exp_hits;
                }

                if family == "generic" {
                    p2b_gen_hits += hits;
                    p2b_gen_evals += heldout.len();
                    p2b_gen_expected += exp_hits;
                }

                p2b_total_hits += hits;
                p2b_total_evals += heldout.len();
                p2b_total_expected += exp_hits;
                p2b_total_fits += 1;
                if full_rec {
                    p2b_total_full_recoveries += 1;
                }
            }

            // Matched W=16 cycle-free Pollard rho on the exact same (curve, target)
            let rho_seed = s_p2b_rho
                .wrapping_add(((cid * p2b_targets_per_curve + tid) as u64).wrapping_mul(0x517C_C1B7_2722_0A95));
            let rho = pollard_rho_w16(curve, q_pt, p2b_rho_width, rho_seed);
            let ok = rho.verified && rho.recovered_k == k;
            p2b_rho_solves += 1;
            if ok {
                p2b_rho_verified += 1;
            }
            p2b_rho_restarts += rho.restarts as u64;
            let s_rho = (rho.group_ops as f64) / sqrt_n;
            p2b_rho_s_all.push(s_rho);
            rho_by_bits
                .entry(bits)
                .or_default()
                .push((curve.order, rho.group_ops, s_rho));
            let _ = family;
        }
    }

    let p2b_z_chance = if p2b_total_expected > 0.0 {
        (p2b_total_hits as f64 - p2b_total_expected) / p2b_total_expected.sqrt()
    } else {
        0.0
    };
    let p2b_nonfull_z = if p2b_nonfull_expected > 0.0 {
        (p2b_nonfull_hits as f64 - p2b_nonfull_expected) / p2b_nonfull_expected.sqrt()
    } else {
        0.0
    };
    let p2b_gen_z = if p2b_gen_expected > 0.0 {
        (p2b_gen_hits as f64 - p2b_gen_expected) / p2b_gen_expected.sqrt()
    } else {
        0.0
    };
    let p2b_wall_s = t_p2b.elapsed().as_secs_f64();
    let total_wall_s = t0.elapsed().as_secs_f64();

    // Format Panel 2B per-degree summary
    let mut p2b_deg_rows = Vec::new();
    for &d in &p2b_degrees {
        let h = *deg_hits.get(&d).unwrap_or(&0);
        let ev = *deg_evals.get(&d).unwrap_or(&0);
        let exp = *deg_expected.get(&d).unwrap_or(&0.0);
        let od = *deg_overdet_hits.get(&d).unwrap_or(&0);
        let nf = *deg_fits.get(&d).unwrap_or(&0);
        let fr = *deg_full_recoveries.get(&d).unwrap_or(&0);
        let obs_rate = (h as f64) / (ev as f64);
        let exp_rate = exp / (ev as f64);
        let z = if exp > 0.0 {
            (h as f64 - exp) / exp.sqrt()
        } else {
            0.0
        };
        p2b_deg_rows.push(format!(
            "{{\"degree\":{},\"fits\":{},\"evals\":{},\"hits\":{},\"expected_hits\":{:.4},\"obs_rate\":{:.8},\"expected_rate\":{:.8},\"z_vs_chance\":{:.4},\"overdet_hits\":{},\"full_recoveries\":{}}}",
            d, nf, ev, h, exp, obs_rate, exp_rate, z, od, fr
        ));
    }

    // Format Panel 2B per-bit-length rho vs Pade cost table
    let mut p2b_bit_rows = Vec::new();
    let mut ratio_18b_pade_over_rho = 0.0f64;
    let mut mean_s_rho_18b = 0.0f64;
    for (&bits, vals) in &rho_by_bits {
        let mean_n = mean(&vals.iter().map(|v| v.0 as f64).collect::<Vec<_>>());
        let mean_ops = mean(&vals.iter().map(|v| v.1 as f64).collect::<Vec<_>>());
        let mean_s = mean(&vals.iter().map(|v| v.2).collect::<Vec<_>>());
        // Generic Pade Gaussian-elimination cost at D = (N-1)/4: (2D+2)^3 / 3 ~ (N/2)^3 / 3 = N^3 / 24 field ops
        let d_gen = (mean_n - 1.0) / 4.0;
        let pade_gauss_ops = (2.0 * d_gen + 2.0).powi(3) / 3.0;
        let pade_over_rho = pade_gauss_ops / mean_ops;
        let pade_lin_over_rho = d_gen / mean_ops;
        if bits == 18 {
            ratio_18b_pade_over_rho = pade_over_rho;
            mean_s_rho_18b = mean_s;
        }
        p2b_bit_rows.push(format!(
            "{{\"bits\":{},\"solves\":{},\"mean_n\":{:.1},\"mean_sqrt_n\":{:.2},\"mean_rho_ops\":{:.2},\"mean_s_rho\":{:.4},\"generic_d_min_est\":{:.1},\"pade_gauss_ops\":{:.2},\"pade_gauss_over_rho\":{:.2},\"pade_linear_d_over_rho\":{:.2}}}",
            bits, vals.len(), mean_n, mean_n.sqrt(), mean_ops, mean_s, d_gen, pade_gauss_ops, pade_over_rho, pade_lin_over_rho
        ));
    }

    let mean_s_rho_all = mean(&p2b_rho_s_all);
    let voronoi_const = 1.0 - std::f64::consts::PI * 3.0f64.sqrt() / 12.0;

    // Emit structured JSON
    let json_out = format!(
        r#"{{
  "study_id": "PRIME-PADE-RATIONAL-LATTES-20261225",
  "wall_s": {{
    "panel1": {p1_wall_s:.4},
    "panel2a": {p2a_wall_s:.4},
    "panel2b": {p2b_wall_s:.4},
    "total": {total_wall_s:.4}
  }},
  "panel1_summary": {{
    "pc1_curves": {pc1_curves},
    "pc1_instances": {pc1_inst},
    "pc1_exact_recoveries": {pc1_exact_recoveries},
    "pc1_k_recoveries": {pc1_k_recoveries},
    "pc1_heldout_hits": {pc1_heldout_hits},
    "pc1_heldout_total": {pc1_heldout_total},
    "pc1_underdeg_false_pos": {pc1_underdeg_false_pos},
    "pc2_curves": {pc2_curves},
    "pc2_instances": {pc2_inst},
    "pc2_exact_recoveries": {pc2_exact_recoveries},
    "pc2_heldout_hits": {pc2_heldout_hits},
    "pc2_heldout_total": {pc2_heldout_total},
    "pc2_min_k_eff_over_sqrt_n": {pc2_min_k_over_sqrt_n:.4},
    "pc2_min_k_eff_over_n": {pc2_min_k_over_n:.5}
  }},
  "panel2a_summary": {{
    "generic_curves": {p2a_gen_curves},
    "generic_targets": {p2a_gen_total},
    "generic_witness_ok": {p2a_gen_witness_ok},
    "generic_mean_ratio": {p2a_gen_mean_r:.5},
    "generic_std_ratio": {p2a_gen_sd_r:.5},
    "generic_full_scalar_count": {p2a_gen_full_count},
    "generic_full_scalar_mean_ratio": {p2a_gen_full_mean_r:.5},
    "generic_full_scalar_std_ratio": {p2a_gen_full_sd_r:.5},
    "generic_full_scalar_z_vs_null": {p2a_gen_full_z:.4},
    "generic_small_scalar_count": {p2a_gen_small_scalar_count},
    "generic_small_scalar_exact_k2": {p2a_gen_small_scalar_exact_k2},
    "generic_null_mean_ratio": {p2a_gen_null_mean_r:.5},
    "generic_null_std_ratio": {p2a_gen_null_sd_r:.5},
    "generic_z_vs_null": {p2a_gen_z:.4},
    "generic_loglog_slope": {p2a_gen_slope:.4},
    "generic_below_sqrt_n": {p2a_gen_below_sqrt_n},
    "j0_curves": {p2a_j0_curves},
    "j0_targets": {p2a_j0_total},
    "j0_witness_ok": {p2a_j0_witness_ok},
    "j0_mean_ratio": {p2a_j0_mean_r:.5},
    "j0_std_ratio": {p2a_j0_sd_r:.5},
    "j0_null_mean_ratio": {p2a_j0_null_mean_r:.5},
    "j0_voronoi_theory_ratio": {voronoi_const:.5},
    "j0_loglog_slope": {p2a_j0_slope:.4},
    "j0_below_sqrt_n": {p2a_j0_below_sqrt_n},
    "j0_incircle_total": {p2a_j0_incircle_total},
    "j0_incircle_exact_eq": {p2a_j0_incircle_exact_eq}
  }},
  "panel2b_summary": {{
    "total_curves": {p2b_total_curves},
    "total_targets": {p2b_rho_solves},
    "total_pade_fits": {p2b_total_fits},
    "total_heldout_evals": {p2b_total_evals},
    "total_heldout_hits": {p2b_total_hits},
    "expected_chance_hits": {p2b_total_expected:.4},
    "obs_hit_rate": {obs_hit_rate:.8},
    "expected_chance_rate": {exp_hit_rate:.8},
    "z_vs_chance": {p2b_z_chance:.4},
    "nonfull_heldout_evals": {p2b_nonfull_evals},
    "nonfull_heldout_hits": {p2b_nonfull_hits},
    "nonfull_expected_hits": {p2b_nonfull_expected:.4},
    "nonfull_z_vs_chance": {p2b_nonfull_z:.4},
    "generic_heldout_evals": {p2b_gen_evals},
    "generic_heldout_hits": {p2b_gen_hits},
    "generic_expected_hits": {p2b_gen_expected:.4},
    "generic_z_vs_chance": {p2b_gen_z:.4},
    "total_full_recoveries": {p2b_total_full_recoveries},
    "rho_solves": {p2b_rho_solves},
    "rho_verified": {p2b_rho_verified},
    "rho_total_restarts": {p2b_rho_restarts},
    "rho_mean_s_all": {mean_s_rho_all:.4},
    "rho_mean_s_18b": {mean_s_rho_18b:.4},
    "pade_gauss_over_rho_18b": {ratio_18b_pade_over_rho:.2}
  }},
  "panel1_pc1_rows": [
    {pc1_rows_joined}
  ],
  "panel1_pc2_rows": [
    {pc2_rows_joined}
  ],
  "panel2a_curve_rows": [
    {p2a_rows_joined}
  ],
  "panel2b_by_degree": [
    {p2b_deg_joined}
  ],
  "panel2b_by_bits": [
    {p2b_bit_joined}
  ],
  "panel2b_full_recoveries": [
    {p2b_full_rec_joined}
  ]
}}
"#,
        pc1_curves = p1_pc1_bits.len(),
        pc1_inst = pc1_rows.len(),
        pc2_curves = p1_pc2_bits.len(),
        pc2_inst = pc2_rows.len(),
        p2a_gen_curves = p2a_gen_bits.len(),
        p2a_gen_full_count = p2a_gen_full_scalar_ratios.len(),
        p2a_j0_curves = p2a_j0_bits.len(),
        p2b_total_curves = p2b_curves.len(),
        obs_hit_rate = (p2b_total_hits as f64) / (p2b_total_evals as f64),
        exp_hit_rate = p2b_total_expected / (p2b_total_evals as f64),
        pc1_rows_joined = pc1_rows.join(",\n    "),
        pc2_rows_joined = pc2_rows.join(",\n    "),
        p2a_rows_joined = p2a_curve_rows.join(",\n    "),
        p2b_deg_joined = p2b_deg_rows.join(",\n    "),
        p2b_bit_joined = p2b_bit_rows.join(",\n    "),
        p2b_full_rec_joined = p2b_full_recovery_rows.join(",\n    "),
    );

    if let Some(parent) = std::path::Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, json_out).expect("write results json");
    println!(
        "Wave 56B completed in {:.2}s (P1 {:.2}s, P2A {:.2}s, P2B {:.2}s) -> {}",
        total_wall_s, p1_wall_s, p2a_wall_s, p2b_wall_s, out_path
    );
}
