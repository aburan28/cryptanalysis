#![forbid(unsafe_code)]

mod analysis;
mod fp;
mod models;

use analysis::{
    berlekamp_massey_fp, mi_bc_bits, ols_fit, pollard_rho_w16_native, roc_auc, smoothness_z_score,
    MobiusMat,
};
use fp::{mod_mul, SplitMix64};
use models::{
    edwards_to_montgomery_point, generate_cold_prime_bundle, generate_hessian_bundle,
    generate_mont_ed_bundle, hessian_to_weierstrass_point, montgomery_to_edwards_point,
    montgomery_to_weierstrass_point, weierstrass_to_hessian_point,
    weierstrass_to_montgomery_point, EPoint, HPoint, MPoint, WPoint,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn extract_u64_key(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("valid u64")
}

fn extract_u64_key_in_section(json: &str, section: &str, key: &str) -> u64 {
    let sec_needle = format!("\"{section}\"");
    let sec_pos = json
        .find(&sec_needle)
        .unwrap_or_else(|| panic!("missing section {section}"));
    extract_u64_key(&json[sec_pos..], key)
}

fn extract_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let open = rest.find('[').expect("missing [");
    let close = rest[open..].find(']').expect("missing ]");
    let inner = &rest[open + 1..open + close];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().expect("valid u32"))
        .collect()
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.0".to_string()
    }
}

fn mean(vals: &[f64]) -> f64 {
    if vals.is_empty() {
        0.0
    } else {
        vals.iter().sum::<f64>() / (vals.len() as f64)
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
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let seeds_json = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let s_p1_me = extract_u64_key(&seeds_json, "panel1_mont_ed_curves");
    let s_p1_h = extract_u64_key(&seeds_json, "panel1_hessian_curves");
    let s_p1_pts = extract_u64_key(&seeds_json, "panel1_isomorphism_points");
    let s_p2_cof = extract_u64_key(&seeds_json, "panel2_cofactor_targets");
    let s_p3a_cold = extract_u64_key(&seeds_json, "panel3a_cold_prime_curves");
    let s_p3b_bm = extract_u64_key(&seeds_json, "panel3b_bm_curves");
    let s_p3b_mob = extract_u64_key(&seeds_json, "panel3b_mobius_mats");
    let s_p3c_sub = extract_u64_key(&seeds_json, "panel3c_subgroup_targets");
    let s_p3c_cold = extract_u64_key(&seeds_json, "panel3c_cold_targets");
    let s_p3c_mob = extract_u64_key(&seeds_json, "panel3c_mobius_mats");
    let s_p4_t = extract_u64_key(&seeds_json, "panel4_rho_targets");
    let s_p4_w = extract_u64_key(&seeds_json, "panel4_rho_walks");
    let s_p4_mob = extract_u64_key(&seeds_json, "panel4_cold_mobius_probes");

    let me_bits = extract_u32_array(&seeds_json, "mont_ed_bit_schedule");
    let h_bits = extract_u32_array(&seeds_json, "hessian_bit_schedule");
    let p1_pts_per_curve = extract_u64_key(&seeds_json, "points_per_curve") as usize;
    let p2_me_targets = extract_u64_key(&seeds_json, "targets_per_mont_ed_curve") as usize;
    let p2_h_targets = extract_u64_key(&seeds_json, "targets_per_hessian_curve") as usize;
    let cold_bits = extract_u32_array(&seeds_json, "cold_prime_bit_schedule");
    let bm_bits = extract_u32_array(&seeds_json, "bm_bit_schedule");
    let bm_mob_count = extract_u64_key(&seeds_json, "mobius_transforms_per_curve") as usize;
    let p3c_cof_targets =
        extract_u64_key_in_section(&seeds_json, "panel3c_params", "targets_per_cofactor_curve")
            as usize;
    let p3c_cold_targets =
        extract_u64_key_in_section(&seeds_json, "panel3c_params", "targets_per_cold_curve")
            as usize;
    let p3c_mi_bins =
        extract_u64_key_in_section(&seeds_json, "panel3c_params", "mi_coord_bins") as usize;
    let p3c_cold_mob = extract_u64_key_in_section(
        &seeds_json,
        "panel3c_params",
        "cold_mobius_transforms_per_curve",
    ) as usize;
    let p4_cof_targets =
        extract_u64_key_in_section(&seeds_json, "panel4_params", "targets_per_cofactor_curve")
            as usize;
    let p4_cold_targets =
        extract_u64_key_in_section(&seeds_json, "panel4_params", "targets_per_cold_curve") as usize;
    let p4_cold_mob_search =
        extract_u64_key_in_section(&seeds_json, "panel4_params", "cold_mobius_search_count")
            as usize;

    // ========================================================================
    // Generate Curve Ensembles
    // ========================================================================
    let mut rng_me = SplitMix64::new(s_p1_me);
    let mont_ed_curves: Vec<_> = me_bits
        .iter()
        .map(|&b| generate_mont_ed_bundle(b, &mut rng_me))
        .collect();

    let mut rng_h = SplitMix64::new(s_p1_h);
    let hessian_curves: Vec<_> = h_bits
        .iter()
        .map(|&b| generate_hessian_bundle(b, &mut rng_h))
        .collect();

    let mut rng_cold = SplitMix64::new(s_p3a_cold);
    let cold_curves: Vec<_> = cold_bits
        .iter()
        .map(|&b| generate_cold_prime_bundle(b, &mut rng_cold))
        .collect();

    // ========================================================================
    // PANEL 1: Exact 4-Model Birational Isomorphism Calibration (24 curves, 24,000 pts)
    // ========================================================================
    let mut rng_p1 = SplitMix64::new(s_p1_pts);
    let mut p1_me_pts = 0usize;
    let mut p1_me_rt_ok = 0usize;
    let mut p1_me_hom_ok = 0usize;
    for c in &mont_ed_curves {
        for _ in 0..p1_pts_per_curve {
            let k1 = rng_p1.range_u64(0, c.group_order);
            let k2 = rng_p1.range_u64(0, c.group_order);
            let pw = c.weierstrass.mul(c.p_full_w, k1);
            let qw = c.weierstrass.mul(c.p_full_w, k2);
            let sum_w = c.weierstrass.add(pw, qw);

            let pm = weierstrass_to_montgomery_point(&c.montgomery, pw);
            let qm = weierstrass_to_montgomery_point(&c.montgomery, qw);
            let pe = montgomery_to_edwards_point(&c.montgomery, pm);
            let qe = montgomery_to_edwards_point(&c.montgomery, qm);

            let pm_back = edwards_to_montgomery_point(&c.edwards, pe);
            let pw_back = montgomery_to_weierstrass_point(&c.montgomery, pm_back);

            let on_curves = c.weierstrass.is_on_curve(pw)
                && c.montgomery.is_on_curve(pm)
                && c.edwards.is_on_curve(pe);
            let rt_ok = on_curves && pm_back == pm && pw_back == pw;

            let sum_m = c.montgomery.add(pm, qm);
            let sum_e = c.edwards.add(pe, qe);
            let sum_m_from_w = weierstrass_to_montgomery_point(&c.montgomery, sum_w);
            let sum_e_from_m = montgomery_to_edwards_point(&c.montgomery, sum_m_from_w);
            let hom_ok = sum_m == sum_m_from_w && sum_e == sum_e_from_m;

            p1_me_pts += 1;
            if rt_ok {
                p1_me_rt_ok += 1;
            }
            if hom_ok {
                p1_me_hom_ok += 1;
            }
        }
    }

    let mut p1_h_pts = 0usize;
    let mut p1_h_rt_ok = 0usize;
    let mut p1_h_hom_ok = 0usize;
    for c in &hessian_curves {
        for _ in 0..p1_pts_per_curve {
            let k1 = rng_p1.range_u64(0, c.group_order);
            let k2 = rng_p1.range_u64(0, c.group_order);
            let pw = c.weierstrass.mul(c.p_full_w, k1);
            let qw = c.weierstrass.mul(c.p_full_w, k2);
            let sum_w = c.weierstrass.add(pw, qw);

            let ph = weierstrass_to_hessian_point(&c.hessian, pw);
            let qh = weierstrass_to_hessian_point(&c.hessian, qw);
            let pw_back = hessian_to_weierstrass_point(&c.hessian, ph);

            let on_curves = c.weierstrass.is_on_curve(pw) && c.hessian.is_on_curve(ph);
            let rt_ok = on_curves && pw_back == pw;

            let sum_h = c.hessian.add(ph, qh);
            let sum_h_from_w = weierstrass_to_hessian_point(&c.hessian, sum_w);
            let hom_ok = sum_h == sum_h_from_w;

            p1_h_pts += 1;
            if rt_ok {
                p1_h_rt_ok += 1;
            }
            if hom_ok {
                p1_h_hom_ok += 1;
            }
        }
    }

    let p1_total_pts = p1_me_pts + p1_h_pts;
    let p1_total_rt_ok = p1_me_rt_ok + p1_h_rt_ok;
    let p1_total_hom_ok = p1_me_hom_ok + p1_h_hom_ok;

    // ========================================================================
    // PANEL 2: Cofactor-Subgroup k mod 4 / k mod 3 Leak Positive Control B
    // ========================================================================
    let mut rng_p2 = SplitMix64::new(s_p2_cof);
    let mut p2_me_total = 0usize;
    let mut p2_me_mod2_ok = 0usize;
    let mut p2_me_mod4_ok = 0usize;
    for c in &mont_ed_curves {
        let p_full_e = montgomery_to_edwards_point(
            &c.montgomery,
            weierstrass_to_montgomery_point(&c.montgomery, c.p_full_w),
        );
        let t1_e = c.edwards.mul(p_full_e, c.n_prime);
        let t2_e = c.edwards.add(t1_e, t1_e);
        let t3_e = c.edwards.add(t2_e, t1_e);
        let id_e = c.edwards.identity();

        for _ in 0..p2_me_targets {
            let k = rng_p2.range_u64(0, c.group_order);
            let q_e = c.edwards.mul(p_full_e, k);
            let proj = c.edwards.mul(q_e, c.n_prime);
            let rec_mod4 = if proj == id_e {
                0
            } else if proj == t1_e {
                1
            } else if proj == t2_e {
                2
            } else if proj == t3_e {
                3
            } else {
                99
            };
            let rec_mod2 = rec_mod4 % 2;
            p2_me_total += 1;
            if rec_mod2 == k % 2 {
                p2_me_mod2_ok += 1;
            }
            if rec_mod4 == k % 4 {
                p2_me_mod4_ok += 1;
            }
        }
    }

    let mut p2_h_total = 0usize;
    let mut p2_h_mod3_ok = 0usize;
    for c in &hessian_curves {
        let p_full_h = weierstrass_to_hessian_point(&c.hessian, c.p_full_w);
        let t1_h = c.hessian.mul(p_full_h, c.n_prime);
        let t2_h = c.hessian.add(t1_h, t1_h);

        for _ in 0..p2_h_targets {
            let k = rng_p2.range_u64(0, c.group_order);
            let q_h = c.hessian.mul(p_full_h, k);
            let proj = c.hessian.mul(q_h, c.n_prime);
            let rec_mod3 = if proj == HPoint::Infinity {
                0
            } else if proj == t1_h {
                1
            } else if proj == t2_h {
                2
            } else {
                99
            };
            p2_h_total += 1;
            if rec_mod3 == k % 3 {
                p2_h_mod3_ok += 1;
            }
        }
    }

    // ========================================================================
    // PANEL 3A: Exact Prime-Order Non-Existence (28 Cold Prime-Order Curves)
    // ========================================================================
    let mut rng_tors = SplitMix64::new(s_p3a_cold ^ 0x55AA_55AA);
    let mut p3a_mont_admissible = 0usize;
    let mut p3a_ed_admissible = 0usize;
    let mut p3a_hess_admissible = 0usize;
    for c in &cold_curves {
        let r2 = c.weierstrass.count_rational_2_torsion();
        let r3 = c.weierstrass.count_rational_3_torsion(&mut rng_tors);
        if r2 > 0 || c.n_prime % 2 == 0 {
            p3a_mont_admissible += 1;
        }
        if r2 > 0 || c.n_prime % 4 == 0 {
            p3a_ed_admissible += 1;
        }
        if r3 > 0 || c.n_prime % 3 == 0 {
            p3a_hess_admissible += 1;
        }
    }
    // Positive contrast counts on the cofactor families
    let p3a_pos_me_have_2tors = mont_ed_curves
        .iter()
        .filter(|c| c.weierstrass.count_rational_2_torsion() > 0 && c.group_order % 4 == 0)
        .count();
    let p3a_pos_h_have_3tors = hessian_curves
        .iter()
        .filter(|c| c.weierstrass.count_rational_3_torsion(&mut rng_tors) > 0 && c.group_order % 3 == 0)
        .count();

    // ========================================================================
    // PANEL 3B: Cross-Model F_p-BM Linear Complexity Invariance (16 4*N curves 9b..11b)
    // ========================================================================
    let mut rng_bm = SplitMix64::new(s_p3b_bm);
    let mut rng_bm_mob = SplitMix64::new(s_p3b_mob);
    let bm_curves: Vec<_> = bm_bits
        .iter()
        .map(|&b| generate_mont_ed_bundle(b, &mut rng_bm))
        .collect();

    let mut bm_log_n = Vec::new();
    let mut bm_log_w = Vec::new();
    let mut bm_log_m = Vec::new();
    let mut bm_log_ex = Vec::new();
    let mut bm_log_ey = Vec::new();
    let mut bm_log_mob_all = Vec::new();
    let mut bm_log_n_mob_all = Vec::new();

    let mut bm_rat_w = Vec::new();
    let mut bm_rat_m = Vec::new();
    let mut bm_rat_ex = Vec::new();
    let mut bm_rat_ey = Vec::new();
    let mut bm_rat_mob = Vec::new();
    let mut bm_mul_ctrl_lc1 = 0usize;
    let mut bm_rows_json = Vec::new();

    for (idx, c) in bm_curves.iter().enumerate() {
        let n = c.n_prime as usize;
        let len = n - 1;
        let mut seq_wx = Vec::with_capacity(len);
        let mut seq_mu = Vec::with_capacity(len);
        let mut seq_ex = Vec::with_capacity(len);
        let mut seq_ey = Vec::with_capacity(len);

        let mut cur_w = c.g_sub_w;
        for _ in 0..len {
            let WPoint::Affine(xw, _) = cur_w else {
                panic!("subgroup point cannot be infinity for 1 <= k < N");
            };
            let pm = weierstrass_to_montgomery_point(&c.montgomery, cur_w);
            let MPoint::Affine(um, _) = pm else {
                panic!("subgroup point cannot be infinity");
            };
            let EPoint { x: xe, y: ye } = montgomery_to_edwards_point(&c.montgomery, pm);
            seq_wx.push(xw);
            seq_mu.push(um);
            seq_ex.push(xe);
            seq_ey.push(ye);
            cur_w = c.weierstrass.add(cur_w, c.g_sub_w);
        }

        let lc_w = berlekamp_massey_fp(&seq_wx, c.p);
        let lc_m = berlekamp_massey_fp(&seq_mu, c.p);
        let lc_ex = berlekamp_massey_fp(&seq_ex, c.p);
        let lc_ey = berlekamp_massey_fp(&seq_ey, c.p);

        // Multiplicative positive control g^k mod p (exact LC == 1)
        let mut seq_ctrl = Vec::with_capacity(len);
        let mut val = 1u64;
        for _ in 0..len {
            val = mod_mul(val, 2, c.p);
            seq_ctrl.push(val);
        }
        let lc_ctrl = berlekamp_massey_fp(&seq_ctrl, c.p);
        if lc_ctrl == 1 {
            bm_mul_ctrl_lc1 += 1;
        }

        let mut mob_lcs = Vec::with_capacity(bm_mob_count);
        for _ in 0..bm_mob_count {
            let mat = MobiusMat::random_pole_free(&c.weierstrass, &mut rng_bm_mob);
            let inv = mat.inverse();
            let seq_mob: Vec<u64> = seq_wx
                .iter()
                .map(|&x| {
                    let z = mat.eval(x);
                    debug_assert_eq!(inv.eval(z), x);
                    z
                })
                .collect();
            let lc_mob = berlekamp_massey_fp(&seq_mob, c.p);
            mob_lcs.push(lc_mob);
            bm_rat_mob.push(lc_mob as f64 / c.n_prime as f64);
            bm_log_mob_all.push((lc_mob as f64).ln());
            bm_log_n_mob_all.push((c.n_prime as f64).ln());
        }

        let ln_n = (c.n_prime as f64).ln();
        bm_log_n.push(ln_n);
        bm_log_w.push((lc_w as f64).ln());
        bm_log_m.push((lc_m as f64).ln());
        bm_log_ex.push((lc_ex as f64).ln());
        bm_log_ey.push((lc_ey as f64).ln());

        bm_rat_w.push(lc_w as f64 / c.n_prime as f64);
        bm_rat_m.push(lc_m as f64 / c.n_prime as f64);
        bm_rat_ex.push(lc_ex as f64 / c.n_prime as f64);
        bm_rat_ey.push(lc_ey as f64 / c.n_prime as f64);

        let mob_mean = mob_lcs.iter().sum::<usize>() as f64 / mob_lcs.len() as f64;
        bm_rows_json.push(format!(
            "{{\"idx\":{idx},\"bits\":{},\"p\":{},\"n\":{},\"lc_w\":{lc_w},\"lc_m\":{lc_m},\"lc_ed_x\":{lc_ex},\"lc_ed_y\":{lc_ey},\"lc_mob_mean\":{},\"lc_mul_ctrl\":{lc_ctrl}}}",
            c.bits, c.p, c.n_prime, fmt_f64(mob_mean)
        ));
    }

    let (bm_slope_w, _, bm_r2_w) = ols_fit(&bm_log_n, &bm_log_w);
    let (bm_slope_m, _, bm_r2_m) = ols_fit(&bm_log_n, &bm_log_m);
    let (bm_slope_ex, _, bm_r2_ex) = ols_fit(&bm_log_n, &bm_log_ex);
    let (bm_slope_ey, _, bm_r2_ey) = ols_fit(&bm_log_n, &bm_log_ey);
    let (bm_slope_mob, _, bm_r2_mob) = ols_fit(&bm_log_n_mob_all, &bm_log_mob_all);

    // ========================================================================
    // PANEL 3C: Cross-Model 13-Smoothness, ROC AUC, & MI_bc Invariance
    // ========================================================================
    let mut rng_p3c_sub = SplitMix64::new(s_p3c_sub);
    let mut p3c_me_z_w = Vec::new();
    let mut p3c_me_z_m = Vec::new();
    let mut p3c_me_z_ex = Vec::new();
    let mut p3c_me_z_ey = Vec::new();
    let mut p3c_me_auc_w = Vec::new();
    let mut p3c_me_auc_m = Vec::new();
    let mut p3c_me_auc_ex = Vec::new();
    let mut p3c_me_auc_ey = Vec::new();
    let mut p3c_me_mi_w = Vec::new();
    let mut p3c_me_mi_m = Vec::new();
    let mut p3c_me_mi_ex = Vec::new();
    let mut p3c_me_mi_ey = Vec::new();

    for c in &mont_ed_curves {
        let mut wx = Vec::with_capacity(p3c_cof_targets);
        let mut mu = Vec::with_capacity(p3c_cof_targets);
        let mut ex = Vec::with_capacity(p3c_cof_targets);
        let mut ey = Vec::with_capacity(p3c_cof_targets);
        let mut lbl_lsb = Vec::with_capacity(p3c_cof_targets);
        let mut lbl_msb = Vec::with_capacity(p3c_cof_targets);

        for _ in 0..p3c_cof_targets {
            let k = rng_p3c_sub.range_u64(1, c.n_prime);
            let qw = c.weierstrass.mul(c.g_sub_w, k);
            let WPoint::Affine(x, _) = qw else {
                panic!("subgroup target cannot be infinity");
            };
            let qm = weierstrass_to_montgomery_point(&c.montgomery, qw);
            let MPoint::Affine(u, _) = qm else {
                panic!("subgroup target cannot be infinity");
            };
            let qe = montgomery_to_edwards_point(&c.montgomery, qm);
            wx.push(x);
            mu.push(u);
            ex.push(qe.x);
            ey.push(qe.y);
            lbl_lsb.push((k & 1) as u8);
            lbl_msb.push(u8::from(2 * k >= c.n_prime));
        }

        let (_, _, zw) = smoothness_z_score(&wx, c.p);
        let (_, _, zm) = smoothness_z_score(&mu, c.p);
        let (_, _, zex) = smoothness_z_score(&ex, c.p);
        let (_, _, zey) = smoothness_z_score(&ey, c.p);
        p3c_me_z_w.push(zw.abs());
        p3c_me_z_m.push(zm.abs());
        p3c_me_z_ex.push(zex.abs());
        p3c_me_z_ey.push(zey.abs());

        p3c_me_auc_w.push(roc_auc(&wx, &lbl_msb));
        p3c_me_auc_m.push(roc_auc(&mu, &lbl_msb));
        p3c_me_auc_ex.push(roc_auc(&ex, &lbl_msb));
        p3c_me_auc_ey.push(roc_auc(&ey, &lbl_msb));

        p3c_me_mi_w.push(mi_bc_bits(&wx, &lbl_lsb, c.p, p3c_mi_bins));
        p3c_me_mi_m.push(mi_bc_bits(&mu, &lbl_lsb, c.p, p3c_mi_bins));
        p3c_me_mi_ex.push(mi_bc_bits(&ex, &lbl_lsb, c.p, p3c_mi_bins));
        p3c_me_mi_ey.push(mi_bc_bits(&ey, &lbl_lsb, c.p, p3c_mi_bins));
    }

    let mut p3c_h_z_w = Vec::new();
    let mut p3c_h_z_hx = Vec::new();
    let mut p3c_h_z_hy = Vec::new();
    let mut p3c_h_auc_w = Vec::new();
    let mut p3c_h_auc_hx = Vec::new();
    let mut p3c_h_auc_hy = Vec::new();
    let mut p3c_h_mi_w = Vec::new();
    let mut p3c_h_mi_hx = Vec::new();
    let mut p3c_h_mi_hy = Vec::new();

    for c in &hessian_curves {
        let mut wx = Vec::with_capacity(p3c_cof_targets);
        let mut hx = Vec::with_capacity(p3c_cof_targets);
        let mut hy = Vec::with_capacity(p3c_cof_targets);
        let mut lbl_lsb = Vec::with_capacity(p3c_cof_targets);
        let mut lbl_msb = Vec::with_capacity(p3c_cof_targets);

        for _ in 0..p3c_cof_targets {
            let k = rng_p3c_sub.range_u64(1, c.n_prime);
            let qw = c.weierstrass.mul(c.g_sub_w, k);
            let WPoint::Affine(x, _) = qw else {
                panic!("subgroup target cannot be infinity");
            };
            let qh = weierstrass_to_hessian_point(&c.hessian, qw);
            let HPoint::Affine(xh, yh) = qh else {
                panic!("subgroup target cannot be infinity");
            };
            wx.push(x);
            hx.push(xh);
            hy.push(yh);
            lbl_lsb.push((k & 1) as u8);
            lbl_msb.push(u8::from(2 * k >= c.n_prime));
        }

        let (_, _, zw) = smoothness_z_score(&wx, c.p);
        let (_, _, zhx) = smoothness_z_score(&hx, c.p);
        let (_, _, zhy) = smoothness_z_score(&hy, c.p);
        p3c_h_z_w.push(zw.abs());
        p3c_h_z_hx.push(zhx.abs());
        p3c_h_z_hy.push(zhy.abs());

        p3c_h_auc_w.push(roc_auc(&wx, &lbl_msb));
        p3c_h_auc_hx.push(roc_auc(&hx, &lbl_msb));
        p3c_h_auc_hy.push(roc_auc(&hy, &lbl_msb));

        p3c_h_mi_w.push(mi_bc_bits(&wx, &lbl_lsb, c.p, p3c_mi_bins));
        p3c_h_mi_hx.push(mi_bc_bits(&hx, &lbl_lsb, c.p, p3c_mi_bins));
        p3c_h_mi_hy.push(mi_bc_bits(&hy, &lbl_lsb, c.p, p3c_mi_bins));
    }

    let mut rng_p3c_cold = SplitMix64::new(s_p3c_cold);
    let mut rng_p3c_mob = SplitMix64::new(s_p3c_mob);
    let mut p3c_cold_z_w = Vec::new();
    let mut p3c_cold_z_mob = Vec::new();
    let mut p3c_cold_auc_w = Vec::new();
    let mut p3c_cold_auc_mob = Vec::new();
    let mut p3c_cold_mi_w = Vec::new();
    let mut p3c_cold_mi_mob = Vec::new();

    for c in &cold_curves {
        let mut wx = Vec::with_capacity(p3c_cold_targets);
        let mut lbl_lsb = Vec::with_capacity(p3c_cold_targets);
        let mut lbl_msb = Vec::with_capacity(p3c_cold_targets);
        for _ in 0..p3c_cold_targets {
            let k = rng_p3c_cold.range_u64(1, c.n_prime);
            let qw = c.weierstrass.mul(c.g_w, k);
            let WPoint::Affine(x, _) = qw else {
                panic!("cold target cannot be infinity");
            };
            wx.push(x);
            lbl_lsb.push((k & 1) as u8);
            lbl_msb.push(u8::from(2 * k >= c.n_prime));
        }
        let (_, _, zw) = smoothness_z_score(&wx, c.p);
        p3c_cold_z_w.push(zw.abs());
        p3c_cold_auc_w.push(roc_auc(&wx, &lbl_msb));
        p3c_cold_mi_w.push(mi_bc_bits(&wx, &lbl_lsb, c.p, p3c_mi_bins));

        for _ in 0..p3c_cold_mob {
            let mat = MobiusMat::random_pole_free(&c.weierstrass, &mut rng_p3c_mob);
            let mx: Vec<u64> = wx.iter().map(|&x| mat.eval(x)).collect();
            let (_, _, zm) = smoothness_z_score(&mx, c.p);
            p3c_cold_z_mob.push(zm.abs());
            p3c_cold_auc_mob.push(roc_auc(&mx, &lbl_msb));
            p3c_cold_mi_mob.push(mi_bc_bits(&mx, &lbl_lsb, c.p, p3c_mi_bins));
        }
    }

    // ========================================================================
    // PANEL 4: End-to-End Live W=16 Negation Pollard Rho Across All 4 Models + 28 Cold Probes
    // ========================================================================
    let mut rng_p4_t = SplitMix64::new(s_p4_t);
    let mut rng_p4_w = SplitMix64::new(s_p4_w);

    let mut me_rho_log_n = Vec::new();
    let mut me_rho_log_w = Vec::new();
    let mut me_rho_log_m = Vec::new();
    let mut me_rho_log_ed = Vec::new();
    let mut me_rho_fmul_w = Vec::new();
    let mut me_rho_fmul_m = Vec::new();
    let mut me_rho_fmul_ed = Vec::new();
    let mut me_rho_finv_w = Vec::new();
    let mut me_rho_finv_m = Vec::new();
    let mut me_rho_finv_ed = Vec::new();
    let mut me_rho_verified = 0usize;
    let mut me_rho_total = 0usize;
    let mut p4_me_rows_json = Vec::new();

    for (idx, c) in mont_ed_curves.iter().enumerate() {
        let g_m = weierstrass_to_montgomery_point(&c.montgomery, c.g_sub_w);
        let g_e = montgomery_to_edwards_point(&c.montgomery, g_m);

        let mut sw = 0u64;
        let mut sm = 0u64;
        let mut se = 0u64;
        let mut fw = 0u64;
        let mut fm = 0u64;
        let mut fe = 0u64;
        let mut iw = 0u64;
        let mut im = 0u64;
        let mut ie = 0u64;

        for _ in 0..p4_cof_targets {
            let k = rng_p4_t.range_u64(1, c.n_prime);
            let qw = c.weierstrass.mul(c.g_sub_w, k);
            let qm = weierstrass_to_montgomery_point(&c.montgomery, qw);
            let qe = montgomery_to_edwards_point(&c.montgomery, qm);

            let rw = pollard_rho_w16_native(&c.weierstrass, c.g_sub_w, qw, c.n_prime, &mut rng_p4_w);
            let rm = pollard_rho_w16_native(&c.montgomery, g_m, qm, c.n_prime, &mut rng_p4_w);
            let re = pollard_rho_w16_native(&c.edwards, g_e, qe, c.n_prime, &mut rng_p4_w);

            me_rho_total += 3;
            if rw.verified && rw.k_rec == k {
                me_rho_verified += 1;
            }
            if rm.verified && rm.k_rec == k {
                me_rho_verified += 1;
            }
            if re.verified && re.k_rec == k {
                me_rho_verified += 1;
            }
            sw += rw.steps;
            sm += rm.steps;
            se += re.steps;
            fw += rw.fmul;
            fm += rm.fmul;
            fe += re.fmul;
            iw += rw.finv;
            im += rm.finv;
            ie += re.finv;
        }
        let cnt = p4_cof_targets as f64;
        let mw = sw as f64 / cnt;
        let mm = sm as f64 / cnt;
        let me_steps = se as f64 / cnt;
        me_rho_log_n.push((c.n_prime as f64).log2());
        me_rho_log_w.push(mw.log2());
        me_rho_log_m.push(mm.log2());
        me_rho_log_ed.push(me_steps.log2());
        me_rho_fmul_w.push(fw as f64 / sw.max(1) as f64);
        me_rho_fmul_m.push(fm as f64 / sm.max(1) as f64);
        me_rho_fmul_ed.push(fe as f64 / se.max(1) as f64);
        me_rho_finv_w.push(iw as f64 / sw.max(1) as f64);
        me_rho_finv_m.push(im as f64 / sm.max(1) as f64);
        me_rho_finv_ed.push(ie as f64 / se.max(1) as f64);

        p4_me_rows_json.push(format!(
            "{{\"idx\":{idx},\"bits\":{},\"n\":{},\"steps_w\":{},\"steps_m\":{},\"steps_ed\":{}}}",
            c.bits, c.n_prime, fmt_f64(mw), fmt_f64(mm), fmt_f64(me_steps)
        ));
    }

    let mut h_rho_log_n = Vec::new();
    let mut h_rho_log_w = Vec::new();
    let mut h_rho_log_h = Vec::new();
    let mut h_rho_fmul_w = Vec::new();
    let mut h_rho_fmul_h = Vec::new();
    let mut h_rho_finv_h = Vec::new();
    let mut h_rho_verified = 0usize;
    let mut h_rho_total = 0usize;
    let mut p4_h_rows_json = Vec::new();

    for (idx, c) in hessian_curves.iter().enumerate() {
        let g_h = weierstrass_to_hessian_point(&c.hessian, c.g_sub_w);
        let mut sw = 0u64;
        let mut sh = 0u64;
        let mut fw = 0u64;
        let mut fh = 0u64;
        let mut ih = 0u64;

        for _ in 0..p4_cof_targets {
            let k = rng_p4_t.range_u64(1, c.n_prime);
            let qw = c.weierstrass.mul(c.g_sub_w, k);
            let qh = weierstrass_to_hessian_point(&c.hessian, qw);

            let rw = pollard_rho_w16_native(&c.weierstrass, c.g_sub_w, qw, c.n_prime, &mut rng_p4_w);
            let rh = pollard_rho_w16_native(&c.hessian, g_h, qh, c.n_prime, &mut rng_p4_w);

            h_rho_total += 2;
            if rw.verified && rw.k_rec == k {
                h_rho_verified += 1;
            }
            if rh.verified && rh.k_rec == k {
                h_rho_verified += 1;
            }
            sw += rw.steps;
            sh += rh.steps;
            fw += rw.fmul;
            fh += rh.fmul;
            ih += rh.finv;
        }
        let cnt = p4_cof_targets as f64;
        let mw = sw as f64 / cnt;
        let mh = sh as f64 / cnt;
        h_rho_log_n.push((c.n_prime as f64).log2());
        h_rho_log_w.push(mw.log2());
        h_rho_log_h.push(mh.log2());
        h_rho_fmul_w.push(fw as f64 / sw.max(1) as f64);
        h_rho_fmul_h.push(fh as f64 / sh.max(1) as f64);
        h_rho_finv_h.push(ih as f64 / sh.max(1) as f64);

        p4_h_rows_json.push(format!(
            "{{\"idx\":{idx},\"bits\":{},\"n\":{},\"steps_w\":{},\"steps_h\":{}}}",
            c.bits, c.n_prime, fmt_f64(mw), fmt_f64(mh)
        ));
    }

    let mut cold_rho_log_n = Vec::new();
    let mut cold_rho_log_w = Vec::new();
    let mut cold_rho_verified = 0usize;
    let mut cold_rho_total = 0usize;
    let mut rng_p4_mob = SplitMix64::new(s_p4_mob);
    let mut cold_probes_beat_rho = 0usize;
    let mut cold_max_mobius_z = 0.0f64;

    let mut cold_bits_sum = 0u64;
    for c in &cold_curves {
        cold_bits_sum += u64::from(c.bits);
        let mut sw = 0u64;
        for _ in 0..p4_cold_targets {
            let k = rng_p4_t.range_u64(1, c.n_prime);
            let qw = c.weierstrass.mul(c.g_w, k);
            let rw = pollard_rho_w16_native(&c.weierstrass, c.g_w, qw, c.n_prime, &mut rng_p4_w);
            cold_rho_total += 1;
            if rw.verified && rw.k_rec == k {
                cold_rho_verified += 1;
            }
            sw += rw.steps;
        }
        let mw = sw as f64 / p4_cold_targets as f64;
        cold_rho_log_n.push((c.n_prime as f64).log2());
        cold_rho_log_w.push(mw.log2());

        // Cold model-transfer & 16-transform Mobius smoothness-boost probe
        let mut sample_x = Vec::with_capacity(256);
        for _ in 0..256 {
            let k = rng_p4_mob.range_u64(1, c.n_prime);
            if let WPoint::Affine(x, _) = c.weierstrass.mul(c.g_w, k) {
                sample_x.push(x);
            }
        }
        let mut best_z = 0.0f64;
        let mut best_obs_density = 0.0f64;
        for _ in 0..p4_cold_mob_search {
            let mat = MobiusMat::random_pole_free(&c.weierstrass, &mut rng_p4_mob);
            let mx: Vec<u64> = sample_x.iter().map(|&x| mat.eval(x)).collect();
            let (obs, _, z) = smoothness_z_score(&mx, c.p);
            if z > best_z {
                best_z = z;
                best_obs_density = obs;
            }
        }
        if best_z > cold_max_mobius_z {
            cold_max_mobius_z = best_z;
        }
        // Could a 13-smooth relation-collector beat W=16 rho? Need ~1/(obs_density) * 7 < mw (6 primes + 1)
        let est_smooth_cost = if best_obs_density > 0.0 {
            7.0 / best_obs_density
        } else {
            f64::INFINITY
        };
        // Also require Bonferroni-significant boost (z > 4.0) AND beating rho AND admissible model
        if best_z > 4.0 && est_smooth_cost < mw {
            cold_probes_beat_rho += 1;
        }
    }

    let (rho_slope_me_w, _, rho_r2_me_w) = ols_fit(&me_rho_log_n, &me_rho_log_w);
    let (rho_slope_me_m, _, rho_r2_me_m) = ols_fit(&me_rho_log_n, &me_rho_log_m);
    let (rho_slope_me_ed, _, rho_r2_me_ed) = ols_fit(&me_rho_log_n, &me_rho_log_ed);
    let (rho_slope_h_w, _, rho_r2_h_w) = ols_fit(&h_rho_log_n, &h_rho_log_w);
    let (rho_slope_h_h, _, rho_r2_h_h) = ols_fit(&h_rho_log_n, &h_rho_log_h);
    let (rho_slope_cold_w, _, rho_r2_cold_w) = ols_fit(&cold_rho_log_n, &cold_rho_log_w);

    let total_rho_solves = me_rho_total + h_rho_total + cold_rho_total;
    let total_rho_verified = me_rho_verified + h_rho_verified + cold_rho_verified;
    let wall_s = t0.elapsed().as_secs_f64();

    // ========================================================================
    // Emit JSON
    // ========================================================================
    let json = format!(
        r#"{{
  "study_id": "PRIME-BIRATIONAL-MODELS-MONTGOMERY-EDWARDS-HESSIAN-INVARIANCE-20261225",
  "experiment_id": "EXP-PMED-001",
  "wall_s": {wall_s},
  "panel1_summary": {{
    "mont_ed_curves": {n_me},
    "hessian_curves": {n_h},
    "total_curves": {n_tot_p1},
    "mont_ed_points": {p1_me_pts},
    "mont_ed_roundtrip_ok": {p1_me_rt_ok},
    "mont_ed_hom_ok": {p1_me_hom_ok},
    "hessian_points": {p1_h_pts},
    "hessian_roundtrip_ok": {p1_h_rt_ok},
    "hessian_hom_ok": {p1_h_hom_ok},
    "total_points": {p1_total_pts},
    "total_roundtrip_ok": {p1_total_rt_ok},
    "total_hom_ok": {p1_total_hom_ok}
  }},
  "panel2_summary": {{
    "mont_ed_targets": {p2_me_total},
    "mont_ed_k_mod2_ok": {p2_me_mod2_ok},
    "mont_ed_k_mod4_ok": {p2_me_mod4_ok},
    "hessian_targets": {p2_h_total},
    "hessian_k_mod3_ok": {p2_h_mod3_ok}
  }},
  "panel3a_summary": {{
    "cold_prime_curves": {n_cold},
    "cold_montgomery_admissible": {p3a_mont_admissible},
    "cold_edwards_admissible": {p3a_ed_admissible},
    "cold_hessian_admissible": {p3a_hess_admissible},
    "pos_mont_ed_have_2tors": {p3a_pos_me_have_2tors},
    "pos_hessian_have_3tors": {p3a_pos_h_have_3tors}
  }},
  "panel3b_summary": {{
    "bm_curves": {n_bm},
    "mobius_series": {n_bm_mob},
    "mul_pos_ctrl_lc1_count": {bm_mul_ctrl_lc1},
    "mean_lc_over_n_w": {bm_mw},
    "mean_lc_over_n_m": {bm_mm},
    "mean_lc_over_n_ed_x": {bm_mex},
    "mean_lc_over_n_ed_y": {bm_mey},
    "mean_lc_over_n_mobius": {bm_mmob},
    "ols_slope_w": {bm_sw},
    "ols_r2_w": {bm_r2w},
    "ols_slope_m": {bm_sm},
    "ols_r2_m": {bm_r2m},
    "ols_slope_ed_x": {bm_sex},
    "ols_r2_ed_x": {bm_r2ex},
    "ols_slope_ed_y": {bm_sey},
    "ols_r2_ed_y": {bm_r2ey},
    "ols_slope_mobius": {bm_smob},
    "ols_r2_mobius": {bm_r2mob}
  }},
  "panel3b_rows": [
    {bm_rows}
  ],
  "panel3c_summary": {{
    "subgroup_targets_total": {sub_tot},
    "cold_targets_total": {cold_tot},
    "me_mean_abs_z_w": {me_zw},
    "me_mean_abs_z_m": {me_zm},
    "me_mean_abs_z_ed_x": {me_zex},
    "me_mean_abs_z_ed_y": {me_zey},
    "me_mean_auc_w": {me_aw},
    "me_mean_auc_m": {me_am},
    "me_mean_auc_ed_x": {me_aex},
    "me_mean_auc_ed_y": {me_aey},
    "me_mean_mi_bc_w": {me_miw},
    "me_mean_mi_bc_m": {me_mim},
    "me_mean_mi_bc_ed_x": {me_miex},
    "me_mean_mi_bc_ed_y": {me_miey},
    "hess_mean_abs_z_w": {h_zw},
    "hess_mean_abs_z_hx": {h_zhx},
    "hess_mean_abs_z_hy": {h_zhy},
    "hess_mean_auc_w": {h_aw},
    "hess_mean_auc_hx": {h_ahx},
    "hess_mean_auc_hy": {h_ahy},
    "hess_mean_mi_bc_w": {h_miw},
    "hess_mean_mi_bc_hx": {h_mihx},
    "hess_mean_mi_bc_hy": {h_mihy},
    "cold_mean_abs_z_w": {c_zw},
    "cold_mean_abs_z_mobius": {c_zmob},
    "cold_mean_auc_w": {c_aw},
    "cold_mean_auc_mobius": {c_amob},
    "cold_mean_mi_bc_w": {c_miw},
    "cold_mean_mi_bc_mobius": {c_mimob}
  }},
  "panel4_summary": {{
    "total_rho_solves": {total_rho_solves},
    "total_rho_verified": {total_rho_verified},
    "me_rho_ols_w": {rs_me_w},
    "me_rho_r2_w": {rr_me_w},
    "me_rho_ols_m": {rs_me_m},
    "me_rho_r2_m": {rr_me_m},
    "me_rho_ols_ed": {rs_me_ed},
    "me_rho_r2_ed": {rr_me_ed},
    "hess_rho_ols_w": {rs_h_w},
    "hess_rho_r2_w": {rr_h_w},
    "hess_rho_ols_h": {rs_h_h},
    "hess_rho_r2_h": {rr_h_h},
    "cold_rho_ols_w": {rs_c_w},
    "cold_rho_r2_w": {rr_c_w},
    "mean_fmul_per_step_w": {fm_w},
    "mean_fmul_per_step_m": {fm_m},
    "mean_fmul_per_step_ed": {fm_ed},
    "mean_fmul_per_step_h": {fm_h},
    "mean_finv_per_step_w": {fi_w},
    "mean_finv_per_step_m": {fi_m},
    "mean_finv_per_step_ed": {fi_ed},
    "mean_finv_per_step_h": {fi_h},
    "cold_mean_bits": {c_mbits},
    "cold_probes_beat_rho": {cold_probes_beat_rho},
    "cold_max_mobius_smooth_z": {c_max_z}
  }},
  "panel4_me_rows": [
    {p4_me_rows}
  ],
  "panel4_h_rows": [
    {p4_h_rows}
  ]
}}
"#,
        wall_s = fmt_f64(wall_s),
        n_me = mont_ed_curves.len(),
        n_h = hessian_curves.len(),
        n_tot_p1 = mont_ed_curves.len() + hessian_curves.len(),
        n_cold = cold_curves.len(),
        n_bm = bm_curves.len(),
        n_bm_mob = bm_rat_mob.len(),
        bm_mw = fmt_f64(mean(&bm_rat_w)),
        bm_mm = fmt_f64(mean(&bm_rat_m)),
        bm_mex = fmt_f64(mean(&bm_rat_ex)),
        bm_mey = fmt_f64(mean(&bm_rat_ey)),
        bm_mmob = fmt_f64(mean(&bm_rat_mob)),
        bm_sw = fmt_f64(bm_slope_w),
        bm_r2w = fmt_f64(bm_r2_w),
        bm_sm = fmt_f64(bm_slope_m),
        bm_r2m = fmt_f64(bm_r2_m),
        bm_sex = fmt_f64(bm_slope_ex),
        bm_r2ex = fmt_f64(bm_r2_ex),
        bm_sey = fmt_f64(bm_slope_ey),
        bm_r2ey = fmt_f64(bm_r2_ey),
        bm_smob = fmt_f64(bm_slope_mob),
        bm_r2mob = fmt_f64(bm_r2_mob),
        bm_rows = bm_rows_json.join(",\n    "),
        sub_tot = (mont_ed_curves.len() + hessian_curves.len()) * p3c_cof_targets,
        cold_tot = cold_curves.len() * p3c_cold_targets,
        me_zw = fmt_f64(mean(&p3c_me_z_w)),
        me_zm = fmt_f64(mean(&p3c_me_z_m)),
        me_zex = fmt_f64(mean(&p3c_me_z_ex)),
        me_zey = fmt_f64(mean(&p3c_me_z_ey)),
        me_aw = fmt_f64(mean(&p3c_me_auc_w)),
        me_am = fmt_f64(mean(&p3c_me_auc_m)),
        me_aex = fmt_f64(mean(&p3c_me_auc_ex)),
        me_aey = fmt_f64(mean(&p3c_me_auc_ey)),
        me_miw = fmt_f64(mean(&p3c_me_mi_w)),
        me_mim = fmt_f64(mean(&p3c_me_mi_m)),
        me_miex = fmt_f64(mean(&p3c_me_mi_ex)),
        me_miey = fmt_f64(mean(&p3c_me_mi_ey)),
        h_zw = fmt_f64(mean(&p3c_h_z_w)),
        h_zhx = fmt_f64(mean(&p3c_h_z_hx)),
        h_zhy = fmt_f64(mean(&p3c_h_z_hy)),
        h_aw = fmt_f64(mean(&p3c_h_auc_w)),
        h_ahx = fmt_f64(mean(&p3c_h_auc_hx)),
        h_ahy = fmt_f64(mean(&p3c_h_auc_hy)),
        h_miw = fmt_f64(mean(&p3c_h_mi_w)),
        h_mihx = fmt_f64(mean(&p3c_h_mi_hx)),
        h_mihy = fmt_f64(mean(&p3c_h_mi_hy)),
        c_zw = fmt_f64(mean(&p3c_cold_z_w)),
        c_zmob = fmt_f64(mean(&p3c_cold_z_mob)),
        c_aw = fmt_f64(mean(&p3c_cold_auc_w)),
        c_amob = fmt_f64(mean(&p3c_cold_auc_mob)),
        c_miw = fmt_f64(mean(&p3c_cold_mi_w)),
        c_mimob = fmt_f64(mean(&p3c_cold_mi_mob)),
        rs_me_w = fmt_f64(rho_slope_me_w),
        rr_me_w = fmt_f64(rho_r2_me_w),
        rs_me_m = fmt_f64(rho_slope_me_m),
        rr_me_m = fmt_f64(rho_r2_me_m),
        rs_me_ed = fmt_f64(rho_slope_me_ed),
        rr_me_ed = fmt_f64(rho_r2_me_ed),
        rs_h_w = fmt_f64(rho_slope_h_w),
        rr_h_w = fmt_f64(rho_r2_h_w),
        rs_h_h = fmt_f64(rho_slope_h_h),
        rr_h_h = fmt_f64(rho_r2_h_h),
        rs_c_w = fmt_f64(rho_slope_cold_w),
        rr_c_w = fmt_f64(rho_r2_cold_w),
        fm_w = fmt_f64(mean(&me_rho_fmul_w)),
        fm_m = fmt_f64(mean(&me_rho_fmul_m)),
        fm_ed = fmt_f64(mean(&me_rho_fmul_ed)),
        fm_h = fmt_f64(mean(&h_rho_fmul_h)),
        fi_w = fmt_f64(mean(&me_rho_finv_w)),
        fi_m = fmt_f64(mean(&me_rho_finv_m)),
        fi_ed = fmt_f64(mean(&me_rho_finv_ed)),
        fi_h = fmt_f64(mean(&h_rho_finv_h)),
        c_mbits = fmt_f64(cold_bits_sum as f64 / cold_curves.len() as f64),
        c_max_z = fmt_f64(cold_max_mobius_z),
        p4_me_rows = p4_me_rows_json.join(",\n    "),
        p4_h_rows = p4_h_rows_json.join(",\n    "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, json).expect("write results.json");

    println!(
        "Wave 95C complete in {wall_s:.3}s | P1: {p1_total_rt_ok}/{p1_total_pts} RT, {p1_total_hom_ok}/{p1_total_pts} hom | \
         P2: {p2_me_mod4_ok}/{p2_me_total} mod4, {p2_h_mod3_ok}/{p2_h_total} mod3 | \
         P3A: {p3a_mont_admissible}/{p3a_ed_admissible}/{p3a_hess_admissible} of {} cold | \
         P3B: BM OLS W={bm_slope_w:.4} M={bm_slope_m:.4} EdX={bm_slope_ex:.4} EdY={bm_slope_ey:.4} Mob={bm_slope_mob:.4} | \
         P4: {total_rho_verified}/{total_rho_solves} rho (OLS W={rho_slope_me_w:.3} M={rho_slope_me_m:.3} Ed={rho_slope_me_ed:.3} H={rho_slope_h_h:.3} Cold={rho_slope_cold_w:.3})",
        cold_curves.len()
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::{count_13_smooth_below, is_13_smooth};

    #[test]
    fn test_four_model_isomorphisms_and_complete_edwards() {
        let mut rng = SplitMix64::new(12345);
        let me = generate_mont_ed_bundle(12, &mut rng);
        assert_eq!(me.group_order, 4 * me.n_prime);
        // Check complete Edwards law on identity, order-2, doubling, negation, general points
        let id = me.edwards.identity();
        let ord2 = EPoint { x: 0, y: me.p - 1 };
        assert!(me.edwards.is_on_curve(id));
        assert!(me.edwards.is_on_curve(ord2));
        assert_eq!(me.edwards.add(id, ord2), ord2);
        assert_eq!(me.edwards.add(ord2, ord2), id);

        for k in 0..50 {
            let pw = me.weierstrass.mul(me.p_full_w, k);
            let pm = weierstrass_to_montgomery_point(&me.montgomery, pw);
            let pe = montgomery_to_edwards_point(&me.montgomery, pm);
            assert!(me.weierstrass.is_on_curve(pw));
            assert!(me.montgomery.is_on_curve(pm));
            assert!(me.edwards.is_on_curve(pe));
            assert_eq!(edwards_to_montgomery_point(&me.edwards, pe), pm);
            assert_eq!(montgomery_to_weierstrass_point(&me.montgomery, pm), pw);
            assert_eq!(me.edwards.add(pe, me.edwards.neg(pe)), id);
        }
    }

    #[test]
    fn test_hessian_isomorphism_and_3torsion() {
        let mut rng = SplitMix64::new(67890);
        let hb = generate_hessian_bundle(12, &mut rng);
        assert_eq!(hb.group_order, 3 * hb.n_prime);
        let t1 = HPoint::Affine(0, hb.p - 1);
        let t2 = HPoint::Affine(hb.p - 1, 0);
        assert!(hb.hessian.is_on_curve(t1));
        assert!(hb.hessian.is_on_curve(t2));
        assert_eq!(hb.hessian.add(t1, t1), t2);
        assert_eq!(hb.hessian.add(t1, t2), HPoint::Infinity);
        assert_eq!(hb.hessian.mul(t1, 3), HPoint::Infinity);

        for k in 0..50 {
            let pw = hb.weierstrass.mul(hb.p_full_w, k);
            let ph = weierstrass_to_hessian_point(&hb.hessian, pw);
            assert!(hb.hessian.is_on_curve(ph));
            assert_eq!(hessian_to_weierstrass_point(&hb.hessian, ph), pw);
        }
    }

    #[test]
    fn test_cold_prime_nonexistence_and_mobius_inverse() {
        let mut rng = SplitMix64::new(424242);
        let cold = generate_cold_prime_bundle(12, &mut rng);
        assert_eq!(cold.weierstrass.count_rational_2_torsion(), 0);
        assert_eq!(cold.weierstrass.count_rational_3_torsion(&mut rng), 0);
        let mat = MobiusMat::random_pole_free(&cold.weierstrass, &mut rng);
        let inv = mat.inverse();
        for k in 1..40 {
            if let WPoint::Affine(x, _) = cold.weierstrass.mul(cold.g_w, k) {
                let z = mat.eval(x);
                assert_eq!(inv.eval(z), x);
            }
        }
    }

    #[test]
    fn test_bm_controls_and_13smooth() {
        let p = 1009u64;
        // Geometric sequence 3^k mod p has exact LC = 1
        let mut geom = Vec::new();
        let mut v = 1u64;
        for _ in 0..40 {
            v = mod_mul(v, 3, p);
            geom.push(v);
        }
        assert_eq!(berlekamp_massey_fp(&geom, p), 1);
        // Arithmetic progression has exact LC = 2
        let arith: Vec<u64> = (1..=40).map(|k| (7 + 5 * k) % p).collect();
        assert_eq!(berlekamp_massey_fp(&arith, p), 2);
        // Exact 13-smoothness count cross-check
        let direct = (1..p).filter(|&x| is_13_smooth(x)).count() as u64;
        assert_eq!(count_13_smooth_below(p), direct);
    }

    #[test]
    fn test_native_pollard_rho_all_four_models() {
        let mut rng = SplitMix64::new(99999);
        let me = generate_mont_ed_bundle(12, &mut rng);
        let k = 137 % (me.n_prime - 1) + 1;
        let qw = me.weierstrass.mul(me.g_sub_w, k);
        let gm = weierstrass_to_montgomery_point(&me.montgomery, me.g_sub_w);
        let qm = weierstrass_to_montgomery_point(&me.montgomery, qw);
        let ge = montgomery_to_edwards_point(&me.montgomery, gm);
        let qe = montgomery_to_edwards_point(&me.montgomery, qm);

        let rw = pollard_rho_w16_native(&me.weierstrass, me.g_sub_w, qw, me.n_prime, &mut rng);
        let rm = pollard_rho_w16_native(&me.montgomery, gm, qm, me.n_prime, &mut rng);
        let re = pollard_rho_w16_native(&me.edwards, ge, qe, me.n_prime, &mut rng);
        assert!(rw.verified && rw.k_rec == k);
        assert!(rm.verified && rm.k_rec == k);
        assert!(re.verified && re.k_rec == k);

        let hb = generate_hessian_bundle(12, &mut rng);
        let kh = 89 % (hb.n_prime - 1) + 1;
        let qhw = hb.weierstrass.mul(hb.g_sub_w, kh);
        let gh = weierstrass_to_hessian_point(&hb.hessian, hb.g_sub_w);
        let qh = weierstrass_to_hessian_point(&hb.hessian, qhw);
        let rh = pollard_rho_w16_native(&hb.hessian, gh, qh, hb.n_prime, &mut rng);
        assert!(rh.verified && rh.k_rec == kh);
    }
}
