#![forbid(unsafe_code)]

use prime_addchain_slp_ggm::*;
use std::env;
use std::fs;
use std::path::Path;

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("parse u64")
}

fn parse_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("[");
    let rb = rest.find(']').expect("]");
    rest[lb + 1..rb]
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("u32"))
            }
        })
        .collect()
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"boot_ci_lo\":{:.6},\"boot_ci_hi\":{:.6}}}",
        o.slope, o.intercept, o.r2, o.boot_ci_lo, o.boot_ci_hi
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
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
    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("Usage: prime_addchain_slp_ggm --seeds SEEDS.json --out results.json");
        std::process::exit(2);
    }

    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let s_p1_curve = parse_u64_field(&seeds_text, "panel1_curve_gen");
    let s_p1_scal = parse_u64_field(&seeds_text, "panel1_scalars");
    let s_p1_msm = parse_u64_field(&seeds_text, "panel1_msm");
    let s_p1_sim256 = parse_u64_field(&seeds_text, "panel1_sim256");
    let s_p2_curve = parse_u64_field(&seeds_text, "panel2_curve_gen");
    let s_p2_hw4 = parse_u64_field(&seeds_text, "panel2_planted_hw4");
    let s_p2_rho = parse_u64_field(&seeds_text, "panel2_rho_walks");
    let s_p3_curve = parse_u64_field(&seeds_text, "panel3_curve_gen");
    let s_p3_cold = parse_u64_field(&seeds_text, "panel3_cold_keys");
    let s_p3_slp = parse_u64_field(&seeds_text, "panel3_slp_trials");
    let s_p4_tgt = parse_u64_field(&seeds_text, "panel4_targets");
    let s_p4_rho = parse_u64_field(&seeds_text, "panel4_rho_walks");
    let s_p4_boot = parse_u64_field(&seeds_text, "panel4_bootstrap");

    let p1_bits = parse_u32_array(&seeds_text, "panel1_curve_bits");
    let p2_bits = parse_u32_array(&seeds_text, "panel2_curve_bits");
    let p34_bits = parse_u32_array(&seeds_text, "panel3_4_curve_bits");

    // =========================================================================
    // PANEL 1: Positive Control A — Forward Addition-Chain & Pippenger MSM
    // =========================================================================
    let mut rng_p1_c = SplitMix64::new(s_p1_curve);
    let mut rng_p1_s = SplitMix64::new(s_p1_scal);
    let mut rng_p1_m = SplitMix64::new(s_p1_msm);
    let mut rng_p1_256 = SplitMix64::new(s_p1_sim256);

    let mut p1_scalar_checks = 0usize;
    let mut p1_scalar_passed = 0usize;
    let mut p1_msm_checks = 0usize;
    let mut p1_msm_passed = 0usize;
    let mut p1_rows_json = Vec::new();
    let mut p1_m256_speedups = Vec::new();
    let mut p1_bin_adds_total = 0u64;
    let mut p1_wnaf_adds_total = [0u64; 6];
    let mut p1_wnaf_len_total = [0u64; 6];
    let mut p1_wnaf_nz_total = [0u64; 6];

    for (cid, &bits) in p1_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_p1_c);
        let mut c_bin_sum = 0u64;
        let mut c_wnaf4_sum = 0u64;
        let mut c_brauer4_sum = 0u64;
        let mut c_lucas_sum = 0u64;

        for _ in 0..100 {
            let k = 1 + rng_p1_s.gen_range(curve.n - 1);
            let mut cb = OpCounter::default();
            let p_bin = scalar_mul_binary(&curve, curve.g, k, &mut cb);
            c_bin_sum += cb.group_ops();
            p1_bin_adds_total += cb.group_adds;

            let mut all_ok = curve.is_on_curve(p_bin);
            for w in 2..=5u32 {
                let mut cw = OpCounter::default();
                let pw = scalar_mul_wnaf(&curve, curve.g, k, w, &mut cw);
                if pw != p_bin {
                    all_ok = false;
                }
                let ds = wnaf_digits_u64(k, w);
                let nz = ds.iter().filter(|&&d| d != 0).count() as u64;
                p1_wnaf_len_total[w as usize] += ds.len() as u64;
                p1_wnaf_nz_total[w as usize] += nz;
                p1_wnaf_adds_total[w as usize] += nz.saturating_sub(1);
                if w == 4 {
                    c_wnaf4_sum += cw.group_ops();
                }
            }
            for w in 2..=4u32 {
                let mut cbr = OpCounter::default();
                let pbr = scalar_mul_brauer(&curve, curve.g, k, w, &mut cbr);
                if pbr != p_bin {
                    all_ok = false;
                }
                if w == 4 {
                    c_brauer4_sum += cbr.group_ops();
                }
            }
            let mut cl = OpCounter::default();
            let pl = scalar_mul_lucas_xonly(&curve, curve.g, k, &mut cl);
            if pl != p_bin {
                all_ok = false;
            }
            c_lucas_sum += cl.group_ops();

            p1_scalar_checks += 1;
            if all_ok {
                p1_scalar_passed += 1;
            }
        }

        let mut msm_sp = [0.0f64; 4];
        for (mi, &m) in [4usize, 16, 64, 256].iter().enumerate() {
            let mut pts = Vec::with_capacity(m);
            let mut scals = Vec::with_capacity(m);
            for _ in 0..m {
                let s1 = 1 + rng_p1_m.gen_range(curve.n - 1);
                let s2 = 1 + rng_p1_m.gen_range(curve.n - 1);
                pts.push(curve.scalar_mul_fast(curve.g, s1));
                scals.push(s2);
            }
            let mut cn = OpCounter::default();
            let rn = msm_naive_binary(&curve, &pts, &scals, &mut cn);
            let c = optimal_pippenger_c(curve.bits, m);
            let mut cp = OpCounter::default();
            let rp = msm_pippenger(&curve, &pts, &scals, c, &mut cp);
            p1_msm_checks += 1;
            if rn == rp {
                p1_msm_passed += 1;
            }
            let sp = (cn.group_ops() as f64) / (cp.group_ops() as f64);
            msm_sp[mi] = sp;
            if m == 256 {
                p1_m256_speedups.push(sp);
            }
        }

        p1_rows_json.push(format!(
            "{{\"id\":{},\"bits\":{},\"p\":{},\"n\":{},\"bin_mean_gops\":{:.2},\"wnaf4_mean_gops\":{:.2},\"brauer4_mean_gops\":{:.2},\"lucas_mean_gops\":{:.2},\"msm_speedup_4\":{:.3},\"msm_speedup_16\":{:.3},\"msm_speedup_64\":{:.3},\"msm_speedup_256\":{:.3}}}",
            cid,
            bits,
            curve.p,
            curve.n,
            c_bin_sum as f64 / 100.0,
            c_wnaf4_sum as f64 / 100.0,
            c_brauer4_sum as f64 / 100.0,
            c_lucas_sum as f64 / 100.0,
            msm_sp[0],
            msm_sp[1],
            msm_sp[2],
            msm_sp[3]
        ));
    }

    let sim256 = run_sim256(1000, &mut rng_p1_256);
    let p1_m256_mean_sp = p1_m256_speedups.iter().sum::<f64>() / (p1_m256_speedups.len() as f64);
    let p1_m256_min_sp = p1_m256_speedups.iter().copied().fold(f64::INFINITY, f64::min);
    let p1_m256_max_sp = p1_m256_speedups.iter().copied().fold(0.0f64, f64::max);

    // =========================================================================
    // PANEL 2: Positive Control B — Planted hw(k)=4 Stinson-Coppersmith vs Rho
    // =========================================================================
    let mut rng_p2_c = SplitMix64::new(s_p2_curve);
    let mut rng_p2_hw = SplitMix64::new(s_p2_hw4);
    let mut rng_p2_rho = SplitMix64::new(s_p2_rho);
    let mut rng_boot = SplitMix64::new(s_p4_boot);

    let mut p2_rows_json = Vec::new();
    let mut p2_bal_verified = 0usize;
    let mut p2_arb_verified = 0usize;
    let mut p2_rho_total = 0usize;
    let mut p2_rho_verified = 0usize;
    let mut p2_xs = Vec::new();
    let mut p2_ys_stinson_ops30 = Vec::new();
    let mut p2_ys_stinson_gops = Vec::new();
    let mut p2_ys_arb_ops30 = Vec::new();
    let mut p2_ys_rho_ops30 = Vec::new();
    let mut p2_ys_rho_gops = Vec::new();
    let mut p2_speedups_20_24 = Vec::new();
    let mut p2_speedups_24 = Vec::new();

    for (cid, &bits) in p2_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_p2_c);
        let k_bal = sample_planted_hw4(&curve, true, &mut rng_p2_hw);
        let q_bal = curve.scalar_mul_fast(curve.g, k_bal);
        let res_bal = solve_stinson_hw4(&curve, q_bal, false);
        if res_bal.verified && res_bal.recovered == Some(k_bal) {
            p2_bal_verified += 1;
        }

        let k_arb = sample_planted_hw4(&curve, false, &mut rng_p2_hw);
        let q_arb = curve.scalar_mul_fast(curve.g, k_arb);
        let res_arb = solve_stinson_hw4(&curve, q_arb, false);
        if res_arb.verified && res_arb.recovered == Some(k_arb) {
            p2_arb_verified += 1;
        }

        // Matched cold W=16 <-1>-Pollard rho (4 seeds per curve)
        let mut rho_ops30_sum = 0.0;
        let mut rho_gops_sum = 0.0;
        let mut rho_ms_sum = 0.0;
        for s_idx in 0..4usize {
            let k_cold = 1 + rng_p2_rho.gen_range(curve.n - 1);
            let q_cold = curve.scalar_mul_fast(curve.g, k_cold);
            let walk_seed = s_p2_rho ^ ((cid as u64) << 16) ^ (s_idx as u64) ^ 0xA5A5_5A5A;
            let res_rho = solve_pollard_rho_w16_neg(&curve, q_cold, walk_seed);
            p2_rho_total += 1;
            if res_rho.verified && res_rho.recovered == Some(k_cold) {
                p2_rho_verified += 1;
            }
            rho_ops30_sum += res_rho.ops.ops30() as f64;
            rho_gops_sum += res_rho.ops.group_ops() as f64;
            rho_ms_sum += res_rho.wall_ms;
        }
        let rho_ops30_mean = rho_ops30_sum / 4.0;
        let rho_gops_mean = rho_gops_sum / 4.0;
        let rho_ms_mean = rho_ms_sum / 4.0;
        let speedup_ops30 = rho_ops30_mean / (res_bal.ops.ops30() as f64);
        let speedup_gops = rho_gops_mean / (res_bal.ops.group_ops() as f64);

        if bits >= 20 {
            p2_speedups_20_24.push(speedup_ops30);
        }
        if bits == 24 {
            p2_speedups_24.push(speedup_ops30);
        }

        p2_xs.push((curve.n as f64).log2());
        p2_ys_stinson_ops30.push((res_bal.ops.ops30() as f64).log2());
        p2_ys_stinson_gops.push((res_bal.ops.group_ops() as f64).log2());
        p2_ys_arb_ops30.push((res_arb.ops.ops30() as f64).log2());
        p2_ys_rho_ops30.push(rho_ops30_mean.log2());
        p2_ys_rho_gops.push(rho_gops_mean.log2());

        p2_rows_json.push(format!(
            "{{\"id\":{},\"bits\":{},\"p\":{},\"n\":{},\"stinson_ops30\":{},\"stinson_gops\":{},\"stinson_ms\":{:.4},\"arb_ops30\":{},\"arb_splits\":{},\"rho_mean_ops30\":{:.1},\"rho_mean_gops\":{:.1},\"rho_mean_ms\":{:.4},\"speedup_ops30\":{:.2},\"speedup_gops\":{:.2}}}",
            cid,
            bits,
            curve.p,
            curve.n,
            res_bal.ops.ops30(),
            res_bal.ops.group_ops(),
            res_bal.wall_ms,
            res_arb.ops.ops30(),
            res_arb.splits_used,
            rho_ops30_mean,
            rho_gops_mean,
            rho_ms_mean,
            speedup_ops30,
            speedup_gops
        ));
    }

    let p2_ols_stinson_ops30 = ols_with_bootstrap(&p2_xs, &p2_ys_stinson_ops30, 1000, &mut rng_boot);
    let p2_ols_stinson_gops = ols_with_bootstrap(&p2_xs, &p2_ys_stinson_gops, 1000, &mut rng_boot);
    let p2_ols_arb_ops30 = ols_with_bootstrap(&p2_xs, &p2_ys_arb_ops30, 1000, &mut rng_boot);
    let p2_ols_rho_ops30 = ols_with_bootstrap(&p2_xs, &p2_ys_rho_ops30, 1000, &mut rng_boot);
    let p2_ols_rho_gops = ols_with_bootstrap(&p2_xs, &p2_ys_rho_gops, 1000, &mut rng_boot);

    let p2_20_24_min = p2_speedups_20_24.iter().copied().fold(f64::INFINITY, f64::min);
    let p2_20_24_max = p2_speedups_20_24.iter().copied().fold(0.0f64, f64::max);
    let p2_24_mean = p2_speedups_24.iter().sum::<f64>() / (p2_speedups_24.len() as f64);

    // =========================================================================
    // PANEL 3: Core Cold Prime-Field E(F_p) Audit (28 Curves 12b..18b)
    // =========================================================================
    let mut rng_p3_c = SplitMix64::new(s_p3_curve);
    let mut rng_p3_cold = SplitMix64::new(s_p3_cold);
    let mut rng_p3_slp = SplitMix64::new(s_p3_slp);

    let mut p3_curves = Vec::with_capacity(p34_bits.len());
    for &bits in &p34_bits {
        p3_curves.push(generate_prime_order_curve(bits, &mut rng_p3_c));
    }

    // 3A & 3B: 28,000 cold keys & coordinate-to-weight leakage audit
    let total_cold = p3_curves.len() * 1000;
    let mut hw_frac_sum = 0.0f64;
    let mut hw_frac_sq = 0.0f64;
    let mut naf_frac_sum = 0.0f64;
    let mut naf_frac_sq = 0.0f64;
    let mut hw_le2_all = 0usize;
    let mut hw_le2_16_18 = 0usize;
    let mut hw_le4_16_18 = 0usize;
    let mut cold_16_18_count = 0usize;
    let mut expected_hw_le2_16_18 = 0.0f64;
    let mut expected_hw_le4_16_18 = 0.0f64;

    let mut obs_xq = Vec::with_capacity(total_cold);
    let mut obs_yq = Vec::with_capacity(total_cold);
    let mut obs_leg = Vec::with_capacity(total_cold);
    let mut obs_x2q = Vec::with_capacity(total_cold);
    let mut bin_xq = Vec::with_capacity(total_cold);
    let mut bin_yq = Vec::with_capacity(total_cold);
    let mut bin_leg = Vec::with_capacity(total_cold);
    let mut bin_x2q = Vec::with_capacity(total_cold);
    let mut lbl_hw_hi = Vec::with_capacity(total_cold);
    let mut lbl_naf_hi = Vec::with_capacity(total_cold);

    for curve in &p3_curves {
        let b = curve.bits as usize;
        let b_f = b as f64;
        if curve.bits >= 16 {
            let c1 = b_f;
            let c2 = b_f * (b_f - 1.0) / 2.0;
            let c3 = c2 * (b_f - 2.0) / 3.0;
            let c4 = c3 * (b_f - 3.0) / 4.0;
            expected_hw_le2_16_18 += 1000.0 * (c1 + c2) / (curve.n as f64);
            expected_hw_le4_16_18 += 1000.0 * (c1 + c2 + c3 + c4) / (curve.n as f64);
        }
        let mut keys = Vec::with_capacity(1000);
        let mut hws = Vec::with_capacity(1000);
        let mut nafs = Vec::with_capacity(1000);
        for _ in 0..1000 {
            let k = 1 + rng_p3_cold.gen_range(curve.n - 1);
            let hw = k.count_ones() as usize;
            let naf = wnaf_digits_u64(k, 2).iter().filter(|&&d| d != 0).count();
            keys.push(k);
            hws.push(hw);
            nafs.push(naf);

            let hf = (hw as f64) / b_f;
            let nf = (naf as f64) / b_f;
            hw_frac_sum += hf;
            hw_frac_sq += hf * hf;
            naf_frac_sum += nf;
            naf_frac_sq += nf * nf;
            if hw <= 2 {
                hw_le2_all += 1;
            }
            if curve.bits >= 16 {
                cold_16_18_count += 1;
                if hw <= 2 {
                    hw_le2_16_18 += 1;
                }
                if hw <= 4 {
                    hw_le4_16_18 += 1;
                }
            }
        }
        let mut sorted_hw = hws.clone();
        sorted_hw.sort_unstable();
        let med_hw = sorted_hw[500];
        let mut sorted_naf = nafs.clone();
        sorted_naf.sort_unstable();
        let med_naf = sorted_naf[500];

        let g_tab = build_jac_table4(curve, curve.g);
        let mut j_q = Vec::with_capacity(1000);
        let mut j_2q = Vec::with_capacity(1000);
        for &k in &keys {
            let jq = eval_jac_window4(curve, &g_tab, k, curve.bits);
            j_2q.push(curve.jac_dbl(jq));
            j_q.push(jq);
        }
        let aff_q = curve.jac_batch_to_affine(&j_q);
        let aff_2q = curve.jac_batch_to_affine(&j_2q);
        let p_f = curve.p as f64;

        for idx in 0..1000 {
            let (xq, yq) = match aff_q[idx] {
                Point::Affine(x, y) => (x, y),
                Point::Inf => (0, 0),
            };
            let x2q = match aff_2q[idx] {
                Point::Affine(x, _) => x,
                Point::Inf => 0,
            };
            let xn = (xq as f64) / p_f;
            let yn = (yq as f64) / p_f;
            let leg = legendre_symbol(xq, curve.p);
            let x2n = (x2q as f64) / p_f;

            obs_xq.push(xn);
            obs_yq.push(yn);
            obs_leg.push(leg as f64);
            obs_x2q.push(x2n);
            bin_xq.push(((xn * 8.0) as usize).min(7));
            bin_yq.push(((yn * 8.0) as usize).min(7));
            bin_leg.push(match leg {
                -1 => 0,
                0 => 1,
                _ => 2,
            });
            bin_x2q.push(((x2n * 8.0) as usize).min(7));
            lbl_hw_hi.push(hws[idx] > med_hw);
            lbl_naf_hi.push(nafs[idx] > med_naf);
        }
    }

    let hw_frac_mean = hw_frac_sum / (total_cold as f64);
    let hw_frac_std = (hw_frac_sq / (total_cold as f64) - hw_frac_mean * hw_frac_mean).max(0.0).sqrt();
    let naf_frac_mean = naf_frac_sum / (total_cold as f64);
    let naf_frac_std = (naf_frac_sq / (total_cold as f64) - naf_frac_mean * naf_frac_mean).max(0.0).sqrt();

    let leakage_specs: [(&str, &[f64], &[usize], usize); 4] = [
        ("x_Q", &obs_xq, &bin_xq, 8),
        ("y_Q", &obs_yq, &bin_yq, 8),
        ("legendre_x_Q", &obs_leg, &bin_leg, 3),
        ("x_2Q", &obs_x2q, &bin_x2q, 8),
    ];
    let mut leakage_json = Vec::new();
    let mut min_auc = 1.0f64;
    let mut max_auc = 0.0f64;
    let mut max_mi_bc = 0.0f64;
    for &(name, scores, bins, nb) in &leakage_specs {
        let auc_hw = exact_roc_auc(scores, &lbl_hw_hi);
        let auc_naf = exact_roc_auc(scores, &lbl_naf_hi);
        let mi_hw = miller_madow_mi_bits(bins, nb, &lbl_hw_hi);
        let mi_naf = miller_madow_mi_bits(bins, nb, &lbl_naf_hi);
        min_auc = min_auc.min(auc_hw).min(auc_naf);
        max_auc = max_auc.max(auc_hw).max(auc_naf);
        max_mi_bc = max_mi_bc.max(mi_hw).max(mi_naf);
        leakage_json.push(format!(
            "{{\"observable\":\"{}\",\"auc_hw\":{:.6},\"auc_naf\":{:.6},\"mi_bc_hw\":{:.6},\"mi_bc_naf\":{:.6}}}",
            name, auc_hw, auc_naf, mi_hw, mi_naf
        ));
    }

    // 3C: Exact Shoup-Nechaev q-Gate Generic SLP Collision Audit
    let q_list = [16usize, 32, 64, 128, 256];
    let mut slp_total_trials = 0usize;
    let mut slp_total_collisions = 0usize;
    let mut slp_total_verified = 0usize;
    let mut slp_expected_exact_sum = 0.0f64;
    let mut slp_expected_ub_sum = 0.0f64;
    let mut slp_dag_trials_total = 0usize;
    let mut slp_dag_coll_total = 0usize;

    // Aggregate by (bits, q) AND by q across all 28 curves
    let mut slp_by_q_obs = [0usize; 5];
    let mut slp_by_q_trials = [0usize; 5];
    let mut slp_by_q_exact = [0.0f64; 5];
    let mut slp_by_q_ub = [0.0f64; 5];
    let mut slp_by_q_dag_obs = [0usize; 5];
    let mut slp_by_q_dag_trials = [0usize; 5];
    let mut slp_18b_rows = Vec::new();
    let mut slp_sig_violations = 0usize;

    for curve in &p3_curves {
        for (qi, &qg) in q_list.iter().enumerate() {
            let cell = run_slp_cell(curve, qg, 100, 20, &mut rng_p3_slp);
            slp_total_trials += cell.trials;
            slp_total_collisions += cell.collisions;
            slp_total_verified += cell.verified_key_recoveries;
            slp_expected_exact_sum += cell.exact_birthday_rate * (cell.trials as f64);
            slp_expected_ub_sum += cell.shoup_nechaev_ub * (cell.trials as f64);
            slp_dag_trials_total += cell.dag_trials;
            slp_dag_coll_total += cell.dag_collisions;

            slp_by_q_obs[qi] += cell.collisions;
            slp_by_q_trials[qi] += cell.trials;
            slp_by_q_exact[qi] += cell.exact_birthday_rate * (cell.trials as f64);
            slp_by_q_ub[qi] += cell.shoup_nechaev_ub * (cell.trials as f64);
            slp_by_q_dag_obs[qi] += cell.dag_collisions;
            slp_by_q_dag_trials[qi] += cell.dag_trials;

            // Check 3-sigma excess above Shoup-Nechaev upper bound
            let mu = cell.shoup_nechaev_ub * (cell.trials as f64);
            let sd = (mu * (1.0 - cell.shoup_nechaev_ub).max(0.0)).sqrt().max(1.0);
            if (cell.collisions as f64) > mu + 3.5 * sd {
                slp_sig_violations += 1;
            }
            if curve.bits == 18 {
                slp_18b_rows.push((qg, cell));
            }
        }
    }
    let slp_agg_obs_over_exact = (slp_total_collisions as f64) / slp_expected_exact_sum;
    let slp_agg_obs_over_ub = (slp_total_collisions as f64) / slp_expected_ub_sum;

    let mut slp_by_q_json = Vec::new();
    for (qi, &qg) in q_list.iter().enumerate() {
        let emp = (slp_by_q_obs[qi] as f64) / (slp_by_q_trials[qi] as f64);
        let ex = slp_by_q_exact[qi] / (slp_by_q_trials[qi] as f64);
        let ub = slp_by_q_ub[qi] / (slp_by_q_trials[qi] as f64);
        let dag_emp = (slp_by_q_dag_obs[qi] as f64) / (slp_by_q_dag_trials[qi] as f64);
        slp_by_q_json.push(format!(
            "{{\"q\":{},\"trials\":{},\"collisions\":{},\"emp_rate\":{:.6},\"exact_birthday_rate\":{:.6},\"shoup_nechaev_ub\":{:.6},\"obs_over_exact\":{:.4},\"dag_rate\":{:.6}}}",
            qg,
            slp_by_q_trials[qi],
            slp_by_q_obs[qi],
            emp,
            ex,
            ub,
            if ex > 0.0 { emp / ex } else { 0.0 },
            dag_emp
        ));
    }

    let mut slp_18b_q_json = Vec::new();
    for &qg in &q_list {
        let matching: Vec<&SlpCellResult> = slp_18b_rows.iter().filter(|(q, _)| *q == qg).map(|(_, c)| c).collect();
        let tr: usize = matching.iter().map(|c| c.trials).sum();
        let co: usize = matching.iter().map(|c| c.collisions).sum();
        let ex: f64 = matching.iter().map(|c| c.exact_birthday_rate * c.trials as f64).sum::<f64>() / (tr as f64);
        let ub: f64 = matching.iter().map(|c| c.shoup_nechaev_ub * c.trials as f64).sum::<f64>() / (tr as f64);
        slp_18b_q_json.push(format!(
            "{{\"q\":{},\"trials\":{},\"collisions\":{},\"emp_rate\":{:.6},\"exact_birthday_rate\":{:.6},\"shoup_nechaev_ub\":{:.6}}}",
            qg, tr, co, (co as f64) / (tr as f64), ex, ub
        ));
    }

    // =========================================================================
    // PANEL 4: End-to-End Live Benchmarks (28 Cold Curves 12b..18b)
    // =========================================================================
    let mut rng_p4_t = SplitMix64::new(s_p4_tgt);
    let mut rng_p4_r = SplitMix64::new(s_p4_rho);

    let mut p4_rows_json = Vec::new();
    let mut p4_xs = Vec::new();
    let mut p4_ys_fwd = Vec::new();
    let mut p4_ys_planted = Vec::new();
    let mut p4_ys_rho = Vec::new();
    let mut p4_ys_mitm = Vec::new();
    let mut p4_ys_fwd_gops = Vec::new();
    let mut p4_ys_planted_gops = Vec::new();
    let mut p4_ys_rho_gops = Vec::new();
    let mut p4_ys_mitm_gops = Vec::new();

    let mut p4_fwd_verified = 0usize;
    let mut p4_planted_verified = 0usize;
    let mut p4_rho_total = 0usize;
    let mut p4_rho_verified = 0usize;
    let mut p4_mitm_verified = 0usize;
    let mut p4_cold_probe_hits_all = 0usize;
    let mut p4_cold_probe_hits_16_18 = 0usize;
    let mut p4_cold_probe_count_16_18 = 0usize;
    let mut p4_rho_wins_ops30 = 0usize;
    let mut p4_rho_wins_ram = 0usize;
    let mut p4_max_rho_ram = 0usize;
    let mut p4_18b_mitm_ram_sum = 0.0;
    let mut p4_18b_gap_sum = 0.0;
    let mut p4_18b_rho_ops_sum = 0.0;
    let mut p4_18b_mitm_ops_sum = 0.0;
    let mut p4_18b_fwd_ops_sum = 0.0;
    let mut p4_18b_cnt = 0usize;

    for (cid, curve) in p3_curves.iter().enumerate() {
        let k_cold = 1 + rng_p4_t.gen_range(curve.n - 1);
        let q_cold = curve.scalar_mul_fast(curve.g, k_cold);

        // Arm 1: forward_4naf_eval (verify primary target + average over 16 uniform cold scalars for low-variance O(log N) OLS)
        let mut c_fwd_primary = OpCounter::default();
        let q_fwd = scalar_mul_wnaf(curve, curve.g, k_cold, 4, &mut c_fwd_primary);
        let mut fwd_ops30_sum = c_fwd_primary.ops30() as f64;
        let mut fwd_gops_sum = c_fwd_primary.group_ops() as f64;
        let mut all_fwd_ok = q_fwd == q_cold;
        for _ in 0..15 {
            let ks = 1 + rng_p4_t.gen_range(curve.n - 1);
            let mut cf = OpCounter::default();
            let pf = scalar_mul_wnaf(curve, curve.g, ks, 4, &mut cf);
            if pf != curve.scalar_mul_fast(curve.g, ks) {
                all_fwd_ok = false;
            }
            fwd_ops30_sum += cf.ops30() as f64;
            fwd_gops_sum += cf.group_ops() as f64;
        }
        if all_fwd_ok {
            p4_fwd_verified += 1;
        }
        let fwd_ops30_mean = fwd_ops30_sum / 16.0;
        let fwd_gops_mean = fwd_gops_sum / 16.0;

        // Arm 2: planted_hw4_stinson_mitm
        let k_plant = sample_planted_hw4(curve, true, &mut rng_p4_t);
        let q_plant = curve.scalar_mul_fast(curve.g, k_plant);
        let res_plant = solve_stinson_hw4(curve, q_plant, false);
        if res_plant.verified && res_plant.recovered == Some(k_plant) {
            p4_planted_verified += 1;
        }

        // Arm 3: pollard_rho_w16_neg (4 seeds/curve = 112 solves)
        let mut rho_ops30_sum = 0.0;
        let mut rho_gops_sum = 0.0;
        let mut rho_ms_sum = 0.0;
        let mut rho_ram = 0usize;
        for s_idx in 0..4usize {
            let walk_seed = s_p4_rho ^ ((cid as u64) << 16) ^ (s_idx as u64) ^ 0x55AA_33CC;
            let res_rho = solve_pollard_rho_w16_neg(curve, q_cold, walk_seed);
            p4_rho_total += 1;
            if res_rho.verified && res_rho.recovered == Some(k_cold) {
                p4_rho_verified += 1;
            }
            rho_ops30_sum += res_rho.ops.ops30() as f64;
            rho_gops_sum += res_rho.ops.group_ops() as f64;
            rho_ms_sum += res_rho.wall_ms;
            rho_ram = rho_ram.max(res_rho.peak_bytes);
            let _ = rng_p4_r.next_u64();
        }
        let rho_ops30_mean = rho_ops30_sum / 4.0;
        let rho_gops_mean = rho_gops_sum / 4.0;
        let rho_ms_mean = rho_ms_sum / 4.0;
        p4_max_rho_ram = p4_max_rho_ram.max(rho_ram);

        // Arm 4: cold_full_split_mitm
        let res_mitm = solve_cold_full_split_mitm(curve, q_cold);
        if res_mitm.verified && res_mitm.recovered == Some(k_cold) {
            p4_mitm_verified += 1;
        }

        // Arm 5: short_chain_hw4_cold_probe (exact hw<=4 solver on cold target)
        let res_probe = solve_stinson_hw4(curve, q_cold, true);
        if res_probe.verified {
            p4_cold_probe_hits_all += 1;
        }
        if curve.bits >= 16 {
            p4_cold_probe_count_16_18 += 1;
            if res_probe.verified {
                p4_cold_probe_hits_16_18 += 1;
            }
        }

        if rho_ops30_mean < (res_mitm.ops.ops30() as f64) {
            p4_rho_wins_ops30 += 1;
        }
        if rho_ram < res_mitm.peak_bytes {
            p4_rho_wins_ram += 1;
        }

        let gap_ratio = rho_ops30_mean / fwd_ops30_mean;
        if curve.bits == 18 {
            p4_18b_mitm_ram_sum += res_mitm.peak_bytes as f64;
            p4_18b_gap_sum += gap_ratio;
            p4_18b_rho_ops_sum += rho_ops30_mean;
            p4_18b_mitm_ops_sum += res_mitm.ops.ops30() as f64;
            p4_18b_fwd_ops_sum += fwd_ops30_mean;
            p4_18b_cnt += 1;
        }

        p4_xs.push((curve.n as f64).log2());
        p4_ys_fwd.push(fwd_ops30_mean.log2());
        p4_ys_planted.push((res_plant.ops.ops30() as f64).log2());
        p4_ys_rho.push(rho_ops30_mean.log2());
        p4_ys_mitm.push((res_mitm.ops.ops30() as f64).log2());
        p4_ys_fwd_gops.push(fwd_gops_mean.log2());
        p4_ys_planted_gops.push((res_plant.ops.group_ops() as f64).log2());
        p4_ys_rho_gops.push(rho_gops_mean.log2());
        p4_ys_mitm_gops.push((res_mitm.ops.group_ops() as f64).log2());

        p4_rows_json.push(format!(
            "{{\"id\":{},\"bits\":{},\"p\":{},\"n\":{},\"fwd_ops30\":{:.1},\"fwd_gops\":{:.2},\"planted_ops30\":{},\"planted_gops\":{},\"rho_mean_ops30\":{:.1},\"rho_mean_gops\":{:.1},\"rho_mean_ms\":{:.4},\"rho_ram\":{},\"mitm_ops30\":{},\"mitm_gops\":{},\"mitm_ms\":{:.4},\"mitm_ram\":{},\"cold_probe_hit\":{},\"gap_rho_over_fwd\":{:.2}}}",
            cid,
            curve.bits,
            curve.p,
            curve.n,
            fwd_ops30_mean,
            fwd_gops_mean,
            res_plant.ops.ops30(),
            res_plant.ops.group_ops(),
            rho_ops30_mean,
            rho_gops_mean,
            rho_ms_mean,
            rho_ram,
            res_mitm.ops.ops30(),
            res_mitm.ops.group_ops(),
            res_mitm.wall_ms,
            res_mitm.peak_bytes,
            res_probe.verified,
            gap_ratio
        ));
    }

    let p4_ols_fwd = ols_with_bootstrap(&p4_xs, &p4_ys_fwd, 1000, &mut rng_boot);
    let p4_ols_planted = ols_with_bootstrap(&p4_xs, &p4_ys_planted, 1000, &mut rng_boot);
    let p4_ols_rho = ols_with_bootstrap(&p4_xs, &p4_ys_rho, 1000, &mut rng_boot);
    let p4_ols_mitm = ols_with_bootstrap(&p4_xs, &p4_ys_mitm, 1000, &mut rng_boot);
    let p4_ols_fwd_gops = ols_with_bootstrap(&p4_xs, &p4_ys_fwd_gops, 1000, &mut rng_boot);
    let p4_ols_planted_gops = ols_with_bootstrap(&p4_xs, &p4_ys_planted_gops, 1000, &mut rng_boot);
    let p4_ols_rho_gops = ols_with_bootstrap(&p4_xs, &p4_ys_rho_gops, 1000, &mut rng_boot);
    let p4_ols_mitm_gops = ols_with_bootstrap(&p4_xs, &p4_ys_mitm_gops, 1000, &mut rng_boot);

    // Format sim256 JSON
    let sim256_wnaf_json: Vec<String> = sim256
        .wnaf_stats
        .iter()
        .map(|s| {
            format!(
                "{{\"w\":{},\"mean_nonzero\":{:.3},\"mean_density\":{:.5},\"theoretical_density\":{:.5},\"add_reduction_pct\":{:.2},\"mean_total_ops\":{:.2}}}",
                s.w, s.mean_nonzero, s.mean_density, s.theoretical_density, s.add_reduction_pct, s.mean_total_ops
            )
        })
        .collect();
    let sim256_msm_json: Vec<String> = sim256
        .msm_stats
        .iter()
        .map(|s| {
            format!(
                "{{\"m\":{},\"c\":{},\"naive_binary_ops\":{:.1},\"pippenger_ops\":{:.1},\"speedup_vs_binary\":{:.3}}}",
                s.m, s.c, s.naive_binary_ops, s.pippenger_ops, s.speedup_vs_binary
            )
        })
        .collect();

    let mut p1_live_wnaf_json = Vec::new();
    for w in 2..=5usize {
        let dens = (p1_wnaf_nz_total[w] as f64) / (p1_wnaf_len_total[w] as f64);
        let red = 100.0 * (1.0 - (p1_wnaf_adds_total[w] as f64) / (p1_bin_adds_total as f64));
        p1_live_wnaf_json.push(format!(
            "{{\"w\":{},\"density\":{:.5},\"add_reduction_pct\":{:.2}}}",
            w, dens, red
        ));
    }

    let c256_4_ratio = (256.0 * 255.0 * 254.0 * 253.0 / 24.0) / 2.0f64.powi(256);

    let out_json = format!(
        "{{\n\
  \"study_id\": \"PRIME-ADDITION-CHAIN-STRAIGHT-LINE-PROGRAM-GGM-20261225\",\n\
  \"expspec_id\": \"EXP-PASL-001\",\n\
  \"panel1_summary\": {{\n\
    \"total_curves\": {},\n\
    \"scalar_parity_checks\": {},\n\
    \"scalar_parity_passed\": {},\n\
    \"msm_parity_checks\": {},\n\
    \"msm_parity_passed\": {},\n\
    \"m256_mean_speedup\": {:.4},\n\
    \"m256_min_speedup\": {:.4},\n\
    \"m256_max_speedup\": {:.4},\n\
    \"live_wnaf_stats\": [{}],\n\
    \"sim256\": {{\n\
      \"trials\": {},\n\
      \"binary_mean_ops\": {:.2},\n\
      \"binary_mean_adds\": {:.2},\n\
      \"lucas_mean_ops\": {:.2},\n\
      \"wnaf\": [{}],\n\
      \"msm\": [{}]\n\
    }}\n\
  }},\n\
  \"panel1_rows\": [{}],\n\
  \"panel2_summary\": {{\n\
    \"total_curves\": {},\n\
    \"planted_bal_verified\": {},\n\
    \"planted_arb_verified\": {},\n\
    \"rho_total_solves\": {},\n\
    \"rho_verified_solves\": {},\n\
    \"ols_stinson_ops30\": {},\n\
    \"ols_stinson_gops\": {},\n\
    \"ols_arb_ops30\": {},\n\
    \"ols_rho_ops30\": {},\n\
    \"ols_rho_gops\": {},\n\
    \"speedup_20_24_min\": {:.2},\n\
    \"speedup_20_24_max\": {:.2},\n\
    \"speedup_24_mean\": {:.2}\n\
  }},\n\
  \"panel2_rows\": [{}],\n\
  \"panel3_summary\": {{\n\
    \"total_curves\": {},\n\
    \"total_cold_keys\": {},\n\
    \"hw_frac_mean\": {:.6},\n\
    \"hw_frac_std\": {:.6},\n\
    \"naf_frac_mean\": {:.6},\n\
    \"naf_frac_std\": {:.6},\n\
    \"hw_le2_all\": {},\n\
    \"hw_le2_16_18\": {},\n\
    \"hw_le4_16_18\": {},\n\
    \"cold_16_18_count\": {},\n\
    \"expected_hw_le2_16_18\": {:.2},\n\
    \"expected_hw_le4_16_18\": {:.2},\n\
    \"c256_4_over_2pow256\": {:.6e},\n\
    \"leakage_min_auc\": {:.6},\n\
    \"leakage_max_auc\": {:.6},\n\
    \"leakage_max_mi_bc\": {:.6},\n\
    \"leakage_observables\": [{}],\n\
    \"slp_total_trials\": {},\n\
    \"slp_total_collisions\": {},\n\
    \"slp_total_verified_recoveries\": {},\n\
    \"slp_agg_obs_over_exact\": {:.4},\n\
    \"slp_agg_obs_over_ub\": {:.4},\n\
    \"slp_sig_violations\": {},\n\
    \"slp_dag_total_trials\": {},\n\
    \"slp_dag_total_collisions\": {},\n\
    \"slp_by_q\": [{}],\n\
    \"slp_18b_by_q\": [{}]\n\
  }},\n\
  \"panel4_summary\": {{\n\
    \"total_curves\": {},\n\
    \"fwd_verified\": {},\n\
    \"planted_verified\": {},\n\
    \"rho_total_solves\": {},\n\
    \"rho_verified_solves\": {},\n\
    \"mitm_verified\": {},\n\
    \"cold_probe_hits_all\": {},\n\
    \"cold_probe_hits_16_18\": {},\n\
    \"cold_probe_count_16_18\": {},\n\
    \"rho_wins_ops30_vs_mitm\": {},\n\
    \"rho_wins_ram_vs_mitm\": {},\n\
    \"max_rho_ram_bytes\": {},\n\
    \"bits_18_mean_mitm_ram_bytes\": {:.1},\n\
    \"bits_18_mean_gap_rho_over_fwd\": {:.2},\n\
    \"bits_18_mean_fwd_ops30\": {:.1},\n\
    \"bits_18_mean_rho_ops30\": {:.1},\n\
    \"bits_18_mean_mitm_ops30\": {:.1},\n\
    \"ols_ops30\": {{\n\
      \"forward_4naf_eval\": {},\n\
      \"planted_hw4_stinson_mitm\": {},\n\
      \"pollard_rho_w16_neg\": {},\n\
      \"cold_full_split_mitm\": {}\n\
    }},\n\
    \"ols_gops\": {{\n\
      \"forward_4naf_eval\": {},\n\
      \"planted_hw4_stinson_mitm\": {},\n\
      \"pollard_rho_w16_neg\": {},\n\
      \"cold_full_split_mitm\": {}\n\
    }}\n\
  }},\n\
  \"panel4_rows\": [{}]\n\
}}\n",
        p1_bits.len(),
        p1_scalar_checks,
        p1_scalar_passed,
        p1_msm_checks,
        p1_msm_passed,
        p1_m256_mean_sp,
        p1_m256_min_sp,
        p1_m256_max_sp,
        p1_live_wnaf_json.join(","),
        sim256.trials,
        sim256.binary_mean_ops,
        sim256.binary_mean_adds,
        sim256.lucas_mean_ops,
        sim256_wnaf_json.join(","),
        sim256_msm_json.join(","),
        p1_rows_json.join(","),
        p2_bits.len(),
        p2_bal_verified,
        p2_arb_verified,
        p2_rho_total,
        p2_rho_verified,
        fmt_ols(&p2_ols_stinson_ops30),
        fmt_ols(&p2_ols_stinson_gops),
        fmt_ols(&p2_ols_arb_ops30),
        fmt_ols(&p2_ols_rho_ops30),
        fmt_ols(&p2_ols_rho_gops),
        p2_20_24_min,
        p2_20_24_max,
        p2_24_mean,
        p2_rows_json.join(","),
        p3_curves.len(),
        total_cold,
        hw_frac_mean,
        hw_frac_std,
        naf_frac_mean,
        naf_frac_std,
        hw_le2_all,
        hw_le2_16_18,
        hw_le4_16_18,
        cold_16_18_count,
        expected_hw_le2_16_18,
        expected_hw_le4_16_18,
        c256_4_ratio,
        min_auc,
        max_auc,
        max_mi_bc,
        leakage_json.join(","),
        slp_total_trials,
        slp_total_collisions,
        slp_total_verified,
        slp_agg_obs_over_exact,
        slp_agg_obs_over_ub,
        slp_sig_violations,
        slp_dag_trials_total,
        slp_dag_coll_total,
        slp_by_q_json.join(","),
        slp_18b_q_json.join(","),
        p3_curves.len(),
        p4_fwd_verified,
        p4_planted_verified,
        p4_rho_total,
        p4_rho_verified,
        p4_mitm_verified,
        p4_cold_probe_hits_all,
        p4_cold_probe_hits_16_18,
        p4_cold_probe_count_16_18,
        p4_rho_wins_ops30,
        p4_rho_wins_ram,
        p4_max_rho_ram,
        p4_18b_mitm_ram_sum / (p4_18b_cnt as f64),
        p4_18b_gap_sum / (p4_18b_cnt as f64),
        p4_18b_fwd_ops_sum / (p4_18b_cnt as f64),
        p4_18b_rho_ops_sum / (p4_18b_cnt as f64),
        p4_18b_mitm_ops_sum / (p4_18b_cnt as f64),
        fmt_ols(&p4_ols_fwd),
        fmt_ols(&p4_ols_planted),
        fmt_ols(&p4_ols_rho),
        fmt_ols(&p4_ols_mitm),
        fmt_ols(&p4_ols_fwd_gops),
        fmt_ols(&p4_ols_planted_gops),
        fmt_ols(&p4_ols_rho_gops),
        fmt_ols(&p4_ols_mitm_gops),
        p4_rows_json.join(",")
    );

    let out_p = Path::new(&out_path);
    if let Some(parent) = out_p.parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(out_p, out_json).expect("write results.json");
    println!(
        "Wave 85D complete: P1 scalar={}/{} msm={}/{} (m256 mean {:.2}x), P2 bal={}/{} arb={}/{} rho={}/{} (stinson slope {:.4} vs rho {:.4}), P3 cold={} AUC=[{:.4},{:.4}] MI_max={:.6} SLP={}/{} verified (obs/exact={:.4}), P4 fwd={}/{} planted={}/{} rho={}/{} mitm={}/{} probe_16_18={}/{}",
        p1_scalar_passed,
        p1_scalar_checks,
        p1_msm_passed,
        p1_msm_checks,
        p1_m256_mean_sp,
        p2_bal_verified,
        p2_bits.len(),
        p2_arb_verified,
        p2_bits.len(),
        p2_rho_verified,
        p2_rho_total,
        p2_ols_stinson_ops30.slope,
        p2_ols_rho_ops30.slope,
        total_cold,
        min_auc,
        max_auc,
        max_mi_bc,
        slp_total_verified,
        slp_total_collisions,
        slp_agg_obs_over_exact,
        p4_fwd_verified,
        p3_curves.len(),
        p4_planted_verified,
        p3_curves.len(),
        p4_rho_verified,
        p4_rho_total,
        p4_mitm_verified,
        p3_curves.len(),
        p4_cold_probe_hits_16_18,
        p4_cold_probe_count_16_18
    );
}
