#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_gl2_rep_dim::{
    find_fp_subgroup_generator, find_t2_subgroup_generator, k2_tate_sl2_embed_c,
    legendre_symbol, lift_gl2_aff, lift_gl2_rot, lift_gl3_weier, miller_madow_mi_bits, mod_mul,
    mod_pow, mod_sub, multiplicative_order, ols_log2, prime_divides_gl_order, random_gl2, roc_auc,
    sample_cold_prime_order_curve, sample_k2_supersingular_curve, sample_panel1_prime,
    solve_ec_pollard_rho_w16, solve_gl2_split_mw_ic, solve_gl2_unipotent_o1,
    solve_mat2_pollard_rho_w16, solve_sl2_nonsplit_mw_ic, solve_sl2_nonsplit_mw_ic_with_counter,
    CurveFp, EcPoint, Mat2, OlsFit, OpCounter, SplitMix64,
};

// ============================================================================
// Minimal Zero-Dep SEEDS.json Reader
// ============================================================================

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let idx = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &json[idx + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("valid u64")
}

fn extract_u64_array(json: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{}\"", key);
    let idx = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &json[idx + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb + 1..].find(']').expect("missing ]");
    let body = &rest[lb + 1..lb + 1 + rb];
    body.split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u64>().expect("valid u64 in array"))
            }
        })
        .collect()
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6},\"n\":{}}}",
        o.slope, o.intercept, o.r2, o.se_slope, o.ci95_lo, o.ci95_hi, o.n
    )
}

fn median_f64(vals: &[f64]) -> f64 {
    let mut v = vals.to_vec();
    v.sort_by(|a, b| a.total_cmp(b));
    let n = v.len();
    if n.is_multiple_of(2) {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    } else {
        v[n / 2]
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
            other => panic!("unknown arg: {}", other),
        }
        i += 1;
    }
    assert!(
        !seeds_path.is_empty() && !out_path.is_empty(),
        "usage: prime_gl2_rep_dim --seeds SEEDS.json --out results.json"
    );

    let total_t0 = Instant::now();
    let seeds_txt = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let s_p1_prime = extract_u64(&seeds_txt, "panel1_prime_gen");
    let s_p1_mat = extract_u64(&seeds_txt, "panel1_matrix_instances");
    let s_p1_ic = extract_u64(&seeds_txt, "panel1_ic_trials");
    let s_p1_rho = extract_u64(&seeds_txt, "panel1_rho_walks");
    let s_p2_prime = extract_u64(&seeds_txt, "panel2_k2_prime_gen");
    let s_p2_hom = extract_u64(&seeds_txt, "panel2_k2_hom_pairs");
    let s_p2_tgt = extract_u64(&seeds_txt, "panel2_k2_targets");
    let s_p3_curve = extract_u64(&seeds_txt, "panel3_cold_curve_gen");
    let s_p3_add = extract_u64(&seeds_txt, "panel3_lift_additions");
    let s_p3_inv = extract_u64(&seeds_txt, "panel3_lift_invariants");
    let s_p4_tgt = extract_u64(&seeds_txt, "panel4_cold_rho_targets");
    let s_p4_walk = extract_u64(&seeds_txt, "panel4_cold_rho_walks");

    let p1_bits: Vec<u32> = extract_u64_array(&seeds_txt, "panel1_prime_bits")
        .into_iter()
        .map(|x| x as u32)
        .collect();
    let p2_bits: Vec<u32> = extract_u64_array(&seeds_txt, "panel2_k2_bits")
        .into_iter()
        .map(|x| x as u32)
        .collect();
    let p3_bits: Vec<u32> = extract_u64_array(&seeds_txt, "panel3_cold_curve_bits")
        .into_iter()
        .map(|x| x as u32)
        .collect();
    let aux_chars: Vec<u64> = extract_u64_array(&seeds_txt, "panel3a_aux_chars");
    let p2_hom_pairs = extract_u64(&seeds_txt, "panel2_hom_pairs_per_curve") as usize;
    let p3a_dim_cap = extract_u64(&seeds_txt, "panel3a_dim_audit_cap");
    let p3b_curves_n = extract_u64(&seeds_txt, "panel3b_cold_curves_count") as usize;
    let p3b_adds_per_curve = extract_u64(&seeds_txt, "panel3b_additions_per_curve") as usize;
    let p3b_inv_per_curve = extract_u64(&seeds_txt, "panel3b_invariant_samples_per_curve") as usize;
    let p3b_mi_bins = extract_u64(&seeds_txt, "panel3b_mi_bins") as usize;
    let p4_rho_seeds = extract_u64(&seeds_txt, "panel4_cold_rho_seeds_per_curve") as usize;

    // ========================================================================
    // PANEL 1: Live Menezes-Wu GL_2(F_p) / SL_2(F_p) Collapse (24 Primes)
    // ========================================================================
    let mut rng_p1p = SplitMix64::new(s_p1_prime);
    let mut rng_p1m = SplitMix64::new(s_p1_mat);
    let mut rng_p1ic = SplitMix64::new(s_p1_ic);
    let mut rng_p1rho = SplitMix64::new(s_p1_rho);

    let mut used_p1 = Vec::new();
    let mut p1_rows_json = Vec::new();
    let mut p1_unip_ver = 0usize;
    let mut p1_split_ic_ver = 0usize;
    let mut p1_split_rho_ver = 0usize;
    let mut p1_ns_ic_ver = 0usize;
    let mut p1_ns_rho_ver = 0usize;

    let mut p1_log_p = Vec::new();
    let mut p1_log_rs = Vec::new();
    let mut p1_log_rn = Vec::new();
    let mut p1_unip_ops = Vec::new();
    let mut p1_split_ic_ops = Vec::new();
    let mut p1_split_ic_fmul = Vec::new();
    let mut p1_split_rho_ops = Vec::new();
    let mut p1_ns_ic_ops = Vec::new();
    let mut p1_ns_ic_fmul = Vec::new();
    let mut p1_ns_rho_ops = Vec::new();

    for (idx, &bits) in p1_bits.iter().enumerate() {
        let pr = sample_panel1_prime(bits, &mut rng_p1p, &used_p1);
        used_p1.push(pr.p);
        let p = pr.p;
        let rs = pr.r_split;
        let rn = pr.r_ns;

        // Class 1: Unipotent U_2(F_p)
        let p_u = random_gl2(p, &mut rng_p1m);
        let p_u_inv = p_u.inv(p).unwrap();
        let a_shift = rng_p1m.gen_range(1, p);
        let a_unip = p_u.mul(Mat2::new(1, a_shift, 0, 1, p), p).mul(p_u_inv, p);
        let k_unip = rng_p1m.gen_range(2, p - 1);
        let b_unip = a_unip.pow(k_unip, p);
        let sol_unip = solve_gl2_unipotent_o1(a_unip, b_unip, p);
        assert!(sol_unip.verified && sol_unip.k_rec == k_unip);
        p1_unip_ver += 1;

        // Class 2: Split diagonalizable GL_2(F_p)
        let l1 = find_fp_subgroup_generator(p, rs);
        let l2 = mod_pow(l1, rng_p1m.gen_range(2, rs - 1), p);
        let p_s = random_gl2(p, &mut rng_p1m);
        let p_s_inv = p_s.inv(p).unwrap();
        let a_split = p_s.mul(Mat2::new(l1, 0, 0, l2, p), p).mul(p_s_inv, p);
        let k_split = rng_p1m.gen_range(2, rs - 1);
        let b_split = a_split.pow(k_split, p);
        let sol_split_ic = solve_gl2_split_mw_ic(a_split, b_split, p, rs, &mut rng_p1ic);
        assert!(sol_split_ic.verified && sol_split_ic.k_rec == k_split);
        p1_split_ic_ver += 1;
        let sol_split_rho = solve_mat2_pollard_rho_w16(a_split, b_split, p, rs, &mut rng_p1rho);
        assert!(sol_split_rho.verified && sol_split_rho.k_rec == k_split);
        p1_split_rho_ver += 1;

        // Class 3: Nonsplit irreducible SL_2(F_p)
        let alpha = find_t2_subgroup_generator(p, rn, &mut rng_p1m);
        let p_n = random_gl2(p, &mut rng_p1m);
        let p_n_inv = p_n.inv(p).unwrap();
        let a_ns = p_n.mul(Mat2::rot(alpha.u, alpha.v, p), p).mul(p_n_inv, p);
        assert_eq!(a_ns.det(p), 1);
        let k_ns = rng_p1m.gen_range(2, rn - 1);
        let b_ns = a_ns.pow(k_ns, p);
        let sol_ns_ic = solve_sl2_nonsplit_mw_ic(a_ns, b_ns, p, rn, &mut rng_p1ic);
        assert!(sol_ns_ic.verified && sol_ns_ic.k_rec == k_ns);
        p1_ns_ic_ver += 1;
        let sol_ns_rho = solve_mat2_pollard_rho_w16(a_ns, b_ns, p, rn, &mut rng_p1rho);
        assert!(sol_ns_rho.verified && sol_ns_rho.k_rec == k_ns);
        p1_ns_rho_ver += 1;

        p1_log_p.push((p as f64).log2());
        p1_log_rs.push((rs as f64).log2());
        p1_log_rn.push((rn as f64).log2());
        p1_unip_ops.push((sol_unip.ops30 as f64).log2());
        p1_split_ic_ops.push((sol_split_ic.ops30 as f64).log2());
        p1_split_ic_fmul.push((sol_split_ic.fmul as f64).log2());
        p1_split_rho_ops.push((sol_split_rho.ops30 as f64).log2());
        p1_ns_ic_ops.push((sol_ns_ic.ops30 as f64).log2());
        p1_ns_ic_fmul.push((sol_ns_ic.fmul as f64).log2());
        p1_ns_rho_ops.push((sol_ns_rho.ops30 as f64).log2());

        p1_rows_json.push(format!(
            concat!(
                "{{\"idx\":{},\"bits\":{},\"p\":{},\"r_split\":{},\"r_ns\":{},",
                "\"unipotent\":{{\"verified\":{},\"ops30\":{},\"fmul\":{},\"finv\":{},\"wall_ms\":{:.4}}},",
                "\"split_mw_ic\":{{\"verified\":{},\"ops30\":{},\"fmul\":{},\"finv\":{},\"fb_size\":{},\"relations\":{},\"trials\":{},\"wall_ms\":{:.4}}},",
                "\"split_rho\":{{\"verified\":{},\"ops30\":{},\"fmul\":{},\"steps\":{},\"wall_ms\":{:.4}}},",
                "\"nonsplit_mw_ic\":{{\"verified\":{},\"ops30\":{},\"fmul\":{},\"finv\":{},\"fb_size\":{},\"relations\":{},\"trials\":{},\"wall_ms\":{:.4}}},",
                "\"nonsplit_rho\":{{\"verified\":{},\"ops30\":{},\"fmul\":{},\"steps\":{},\"wall_ms\":{:.4}}}}}"
            ),
            idx, bits, p, rs, rn,
            sol_unip.verified, sol_unip.ops30, sol_unip.fmul, sol_unip.finv, sol_unip.wall_ms,
            sol_split_ic.verified, sol_split_ic.ops30, sol_split_ic.fmul, sol_split_ic.finv, sol_split_ic.fb_size, sol_split_ic.relations, sol_split_ic.trials, sol_split_ic.wall_ms,
            sol_split_rho.verified, sol_split_rho.ops30, sol_split_rho.fmul, sol_split_rho.trials, sol_split_rho.wall_ms,
            sol_ns_ic.verified, sol_ns_ic.ops30, sol_ns_ic.fmul, sol_ns_ic.finv, sol_ns_ic.fb_size, sol_ns_ic.relations, sol_ns_ic.trials, sol_ns_ic.wall_ms,
            sol_ns_rho.verified, sol_ns_rho.ops30, sol_ns_rho.fmul, sol_ns_rho.trials, sol_ns_rho.wall_ms,
        ));
    }

    let ols_p1_unip = ols_log2(&p1_log_p, &p1_unip_ops);
    let ols_p1_split_ic = ols_log2(&p1_log_rs, &p1_split_ic_ops);
    let ols_p1_split_ic_fmul = ols_log2(&p1_log_rs, &p1_split_ic_fmul);
    let ols_p1_split_rho = ols_log2(&p1_log_rs, &p1_split_rho_ops);
    let ols_p1_ns_ic = ols_log2(&p1_log_rn, &p1_ns_ic_ops);
    let ols_p1_ns_ic_fmul = ols_log2(&p1_log_rn, &p1_ns_ic_fmul);
    let ols_p1_ns_rho = ols_log2(&p1_log_rn, &p1_ns_rho_ops);

    // ========================================================================
    // PANEL 2: Live Faithful k=2 Supersingular E(F_p) -> SL_2(F_p) (16 Curves)
    // ========================================================================
    let mut rng_p2p = SplitMix64::new(s_p2_prime);
    let mut rng_p2h = SplitMix64::new(s_p2_hom);
    let mut rng_p2t = SplitMix64::new(s_p2_tgt);
    let mut rng_p2_ic = SplitMix64::new(s_p2_tgt ^ 0xA5A5_5A5A_1234_5678);
    let mut rng_p2_rho = SplitMix64::new(s_p2_tgt ^ 0x5A5A_A5A5_8765_4321);

    let mut used_p2 = Vec::new();
    let mut p2_rows_json = Vec::new();
    let mut p2_hom_total = 0usize;
    let mut p2_hom_passed = 0usize;
    let mut p2_det1_passed = 0usize;
    let mut p2_faithful_curves = 0usize;
    let mut p2_mw_ver = 0usize;
    let mut p2_rho_ver = 0usize;

    let mut p2_log_n = Vec::new();
    let mut p2_mw_ops = Vec::new();
    let mut p2_mw_fmul = Vec::new();
    let mut p2_rho_ops = Vec::new();

    for (idx, &bits) in p2_bits.iter().enumerate() {
        let kc = sample_k2_supersingular_curve(bits, &mut rng_p2p, &used_p2);
        used_p2.push(kc.p);

        // Homomorphism audit: 100 exact pairs per curve (1,600 total)
        let mut dummy = OpCounter::new();
        let (_, mg_check) = k2_tate_sl2_embed_c(&kc.curve, kc.n, kc.g, kc.g, &mut dummy);
        let faithful = mg_check != Mat2::ID
            && mg_check.det(kc.p) == 1
            && mg_check.pow(kc.n, kc.p) == Mat2::ID;
        if faithful {
            p2_faithful_curves += 1;
        }
        let mut curve_hom_ok = 0usize;
        for _ in 0..p2_hom_pairs {
            let s1 = rng_p2h.gen_range(1, kc.n);
            let s2 = rng_p2h.gen_range(1, kc.n);
            let pt1 = kc.curve.mul(kc.g, s1);
            let pt2 = kc.curve.mul(kc.g, s2);
            let pt12 = kc.curve.add(pt1, pt2);
            let (_, m1) = k2_tate_sl2_embed_c(&kc.curve, kc.n, pt1, kc.g, &mut dummy);
            let (_, m2) = k2_tate_sl2_embed_c(&kc.curve, kc.n, pt2, kc.g, &mut dummy);
            let (_, m12) = k2_tate_sl2_embed_c(&kc.curve, kc.n, pt12, kc.g, &mut dummy);
            p2_hom_total += 1;
            if m1.det(kc.p) == 1 && m2.det(kc.p) == 1 && m12.det(kc.p) == 1 {
                p2_det1_passed += 1;
            }
            if m12 == m1.mul(m2, kc.p) {
                p2_hom_passed += 1;
                curve_hom_ok += 1;
            }
        }

        // Live ECDLP solve via Tate embedding -> SL_2(F_p) -> Menezes-Wu Z[i] IC
        let k_secret = rng_p2t.gen_range(2, kc.n - 1);
        let q_pt = kc.curve.mul(kc.g, k_secret);

        let t0 = Instant::now();
        let mut ctr = OpCounter::new();
        let (_, mg) = k2_tate_sl2_embed_c(&kc.curve, kc.n, kc.g, kc.g, &mut ctr);
        let (_, mq) = k2_tate_sl2_embed_c(&kc.curve, kc.n, q_pt, kc.g, &mut ctr);
        let embed_ops30 = ctr.ops30();
        let (k_rec, mat_ver, fb_size, relations, trials) =
            solve_sl2_nonsplit_mw_ic_with_counter(mg, mq, kc.p, kc.n, &mut rng_p2_ic, &mut ctr);
        let mw_wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
        let ec_ver = mat_ver && kc.curve.mul(kc.g, k_rec) == q_pt;
        assert!(ec_ver && k_rec == k_secret);
        p2_mw_ver += 1;

        // Matched Pollard rho on same k=2 curve
        let rho_sol = solve_ec_pollard_rho_w16(&kc.curve, kc.g, q_pt, kc.n, &mut rng_p2_rho);
        assert!(rho_sol.verified && rho_sol.k_rec == k_secret);
        p2_rho_ver += 1;

        p2_log_n.push((kc.n as f64).log2());
        p2_mw_ops.push((ctr.ops30() as f64).log2());
        p2_mw_fmul.push((ctr.fmul as f64).log2());
        p2_rho_ops.push((rho_sol.ops30 as f64).log2());

        p2_rows_json.push(format!(
            concat!(
                "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"faithful\":{},",
                "\"hom_ok\":{},\"hom_total\":{},",
                "\"k2_embed_mw_ic\":{{\"verified\":{},\"embed_ops30\":{},\"total_ops30\":{},\"fmul\":{},\"finv\":{},\"fb_size\":{},\"relations\":{},\"trials\":{},\"wall_ms\":{:.4}}},",
                "\"k2_rho\":{{\"verified\":{},\"ops30\":{},\"fmul\":{},\"steps\":{},\"wall_ms\":{:.4}}}}}"
            ),
            idx, bits, kc.p, kc.n, faithful,
            curve_hom_ok, p2_hom_pairs,
            ec_ver, embed_ops30, ctr.ops30(), ctr.fmul, ctr.finv, fb_size, relations, trials, mw_wall_ms,
            rho_sol.verified, rho_sol.ops30, rho_sol.fmul, rho_sol.steps, rho_sol.wall_ms,
        ));
    }

    let ols_p2_mw = ols_log2(&p2_log_n, &p2_mw_ops);
    let ols_p2_mw_fmul = ols_log2(&p2_log_n, &p2_mw_fmul);
    let ols_p2_rho = ols_log2(&p2_log_n, &p2_rho_ops);

    // ========================================================================
    // PANEL 3A: Cold Prime-Order E(F_p) Rep-Dim Wall (32 Curves 12b..20b)
    // ========================================================================
    let mut rng_p3c = SplitMix64::new(s_p3_curve);
    let mut used_p3 = Vec::new();
    let mut cold_curves = Vec::with_capacity(p3_bits.len());

    let mut p3a_rows_json = Vec::new();
    let mut p3a_no_div_le32 = 0usize;
    let mut p3a_aux_pairs_total = 0usize;
    let mut p3a_aux_le32_hits = 0usize;
    let mut p3a_log_n = Vec::new();
    let mut p3a_log_dmin = Vec::new();
    let mut p3a_log_matvec = Vec::new();
    let mut p3a_dmin_ratios = Vec::new();
    let mut p3a_matvec_gt_sqrt = 0usize;

    for (idx, &bits) in p3_bits.iter().enumerate() {
        let cc = sample_cold_prime_order_curve(bits, &mut rng_p3c, &used_p3);
        used_p3.push(cc.p);
        let d_min_p = multiplicative_order(cc.p, cc.n);
        let div_le32 = prime_divides_gl_order(cc.n, cc.p, p3a_dim_cap);
        assert_eq!(div_le32, d_min_p <= p3a_dim_cap);
        if !div_le32 {
            p3a_no_div_le32 += 1;
        }
        let ratio = (d_min_p as f64) / (cc.n as f64);
        p3a_dmin_ratios.push(ratio);

        let mut aux_dmins = Vec::new();
        for &q in &aux_chars {
            let dq = multiplicative_order(q, cc.n);
            p3a_aux_pairs_total += 1;
            if dq <= p3a_dim_cap {
                p3a_aux_le32_hits += 1;
            }
            aux_dmins.push(dq);
        }

        let matvec_ops = (d_min_p as f64) * (d_min_p as f64);
        let sqrt_n = (cc.n as f64).sqrt();
        if matvec_ops > sqrt_n {
            p3a_matvec_gt_sqrt += 1;
        }

        p3a_log_n.push((cc.n as f64).log2());
        p3a_log_dmin.push((d_min_p as f64).log2());
        p3a_log_matvec.push(matvec_ops.log2());

        let aux_str = aux_dmins
            .iter()
            .map(|x| x.to_string())
            .collect::<Vec<_>>()
            .join(",");
        p3a_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"n\":{},\"d_min_fp\":{},\"d_min_over_n\":{:.6},\"divides_gl_le32\":{},\"aux_d_mins\":[{}],\"matvec_ops_floor\":{:.1}}}",
            idx, bits, cc.p, cc.a, cc.b, cc.n, d_min_p, ratio, div_le32, aux_str, matvec_ops
        ));
        cold_curves.push((cc, d_min_p));
    }

    let ols_p3a_dmin = ols_log2(&p3a_log_n, &p3a_log_dmin);
    let ols_p3a_matvec = ols_log2(&p3a_log_n, &p3a_log_matvec);
    let median_dmin_over_n = median_f64(&p3a_dmin_ratios);
    let min_dmin_fp = cold_curves.iter().map(|(_, d)| *d).min().unwrap();
    let max_dmin_fp = cold_curves.iter().map(|(_, d)| *d).max().unwrap();

    // ========================================================================
    // PANEL 3B: Heuristic GL_2 / GL_3 Coordinate-to-Matrix Lift Audit (28 Curves)
    // ========================================================================
    let mut rng_p3a = SplitMix64::new(s_p3_add);
    let mut rng_p3i = SplitMix64::new(s_p3_inv);

    let mut total_cold_additions = 0usize;
    let mut gl2_rot_hom_hits = 0usize;
    let mut gl2_aff_hom_hits = 0usize;
    let mut gl3_weier_hom_hits = 0usize;

    let total_inv_samples = p3b_curves_n * p3b_inv_per_curve;
    let mut lbl_parity = Vec::with_capacity(total_inv_samples);
    let mut lbl_half = Vec::with_capacity(total_inv_samples);

    let mut feat_tr_gl2_rot = Vec::with_capacity(total_inv_samples);
    let mut feat_det_gl2_rot = Vec::with_capacity(total_inv_samples);
    let mut feat_disc_gl2_aff = Vec::with_capacity(total_inv_samples);
    let mut feat_tr_gl3 = Vec::with_capacity(total_inv_samples);
    let mut feat_det_gl3 = Vec::with_capacity(total_inv_samples);

    let mut bin_tr_gl2_rot = Vec::with_capacity(total_inv_samples);
    let mut bin_det_gl2_rot = Vec::with_capacity(total_inv_samples);
    let mut bin_tr_gl3 = Vec::with_capacity(total_inv_samples);
    let mut bin_det_gl3 = Vec::with_capacity(total_inv_samples);

    for (cc, _) in cold_curves.iter().take(p3b_curves_n) {
        let curve = CurveFp {
            p: cc.p,
            a: cc.a,
            b: cc.b,
        };
        let p = cc.p;
        // Exactly 1,000 cold affine point additions per curve (28,000 total)
        let mut done_adds = 0usize;
        while done_adds < p3b_adds_per_curve {
            let s1 = rng_p3a.gen_range(1, cc.n);
            let s2 = rng_p3a.gen_range(1, cc.n);
            if (s1 + s2) % cc.n == 0 {
                continue;
            }
            let p1 = curve.mul(cc.g, s1);
            let p2 = curve.mul(cc.g, s2);
            let p12 = curve.add(p1, p2);
            if let (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2), EcPoint::Aff(x12, y12)) =
                (p1, p2, p12)
            {
                done_adds += 1;
                total_cold_additions += 1;
                if lift_gl2_rot(x12, y12, p) == lift_gl2_rot(x1, y1, p).mul(lift_gl2_rot(x2, y2, p), p) {
                    gl2_rot_hom_hits += 1;
                }
                if lift_gl2_aff(x12, y12, p) == lift_gl2_aff(x1, y1, p).mul(lift_gl2_aff(x2, y2, p), p) {
                    gl2_aff_hom_hits += 1;
                }
                if lift_gl3_weier(x12, y12, cc.a, p)
                    == lift_gl3_weier(x1, y1, cc.a, p).mul(lift_gl3_weier(x2, y2, cc.a, p), p)
                {
                    gl3_weier_hom_hits += 1;
                }
            }
        }
        // 1,000 labeled scalar points per curve (28,000 total) for AUC & MI_bc
        let pf = p as f64;
        for _ in 0..p3b_inv_per_curve {
            let k = rng_p3i.gen_range(1, cc.n);
            let pt = curve.mul(cc.g, k);
            let EcPoint::Aff(x, y) = pt else { continue };
            let m2r = lift_gl2_rot(x, y, p);
            let m2a = lift_gl2_aff(x, y, p);
            let m3 = lift_gl3_weier(x, y, cc.a, p);

            let tr2r = m2r.trace(p);
            let det2r = m2r.det(p);
            let tr2a = m2a.trace(p);
            let det2a = m2a.det(p);
            let disc2a = mod_sub(mod_mul(tr2a, tr2a, p), mod_mul(4 % p, det2a, p), p);
            let leg_disc = legendre_symbol(disc2a, p);
            let tr3 = m3.trace(p);
            let det3 = m3.det(p);

            lbl_parity.push((k & 1) as u8);
            lbl_half.push(u8::from(k >= cc.n / 2));

            feat_tr_gl2_rot.push((tr2r as f64) / pf);
            feat_det_gl2_rot.push((det2r as f64) / pf);
            feat_disc_gl2_aff.push(leg_disc as f64);
            feat_tr_gl3.push((tr3 as f64) / pf);
            feat_det_gl3.push((det3 as f64) / pf);

            bin_tr_gl2_rot.push(((tr2r as u128 * p3b_mi_bins as u128) / p as u128) as usize);
            bin_det_gl2_rot.push(((det2r as u128 * p3b_mi_bins as u128) / p as u128) as usize);
            bin_tr_gl3.push(((tr3 as u128 * p3b_mi_bins as u128) / p as u128) as usize);
            bin_det_gl3.push(((det3 as u128 * p3b_mi_bins as u128) / p as u128) as usize);
        }
    }

    let aucs = [
        ("tr_gl2_rot_parity", roc_auc(&feat_tr_gl2_rot, &lbl_parity)),
        ("det_gl2_rot_parity", roc_auc(&feat_det_gl2_rot, &lbl_parity)),
        ("disc_gl2_aff_parity", roc_auc(&feat_disc_gl2_aff, &lbl_parity)),
        ("tr_gl3_parity", roc_auc(&feat_tr_gl3, &lbl_parity)),
        ("det_gl3_parity", roc_auc(&feat_det_gl3, &lbl_parity)),
        ("tr_gl2_rot_half", roc_auc(&feat_tr_gl2_rot, &lbl_half)),
        ("det_gl2_rot_half", roc_auc(&feat_det_gl2_rot, &lbl_half)),
        ("disc_gl2_aff_half", roc_auc(&feat_disc_gl2_aff, &lbl_half)),
        ("tr_gl3_half", roc_auc(&feat_tr_gl3, &lbl_half)),
        ("det_gl3_half", roc_auc(&feat_det_gl3, &lbl_half)),
    ];
    let mis = [
        ("tr_gl2_rot_parity", miller_madow_mi_bits(&bin_tr_gl2_rot, &lbl_parity, p3b_mi_bins)),
        ("det_gl2_rot_parity", miller_madow_mi_bits(&bin_det_gl2_rot, &lbl_parity, p3b_mi_bins)),
        ("tr_gl3_parity", miller_madow_mi_bits(&bin_tr_gl3, &lbl_parity, p3b_mi_bins)),
        ("det_gl3_parity", miller_madow_mi_bits(&bin_det_gl3, &lbl_parity, p3b_mi_bins)),
        ("tr_gl2_rot_half", miller_madow_mi_bits(&bin_tr_gl2_rot, &lbl_half, p3b_mi_bins)),
        ("det_gl2_rot_half", miller_madow_mi_bits(&bin_det_gl2_rot, &lbl_half, p3b_mi_bins)),
        ("tr_gl3_half", miller_madow_mi_bits(&bin_tr_gl3, &lbl_half, p3b_mi_bins)),
        ("det_gl3_half", miller_madow_mi_bits(&bin_det_gl3, &lbl_half, p3b_mi_bins)),
    ];
    let min_auc = aucs.iter().map(|(_, v)| *v).fold(f64::INFINITY, f64::min);
    let max_auc = aucs.iter().map(|(_, v)| *v).fold(f64::NEG_INFINITY, f64::max);
    let max_mi_bc = mis.iter().map(|(_, v)| *v).fold(0.0f64, f64::max);

    // ========================================================================
    // PANEL 4: End-to-End Cold W=16 Pollard Rho (28 Curves x 4 Seeds = 112)
    // ========================================================================
    let mut rng_p4t = SplitMix64::new(s_p4_tgt);
    let mut rng_p4w = SplitMix64::new(s_p4_walk);

    let mut p4_rows_json = Vec::new();
    let mut p4_rho_total = 0usize;
    let mut p4_rho_ver = 0usize;
    let mut p4_max_peak_bytes = 0usize;
    let mut p4_matvec_beats_rho_count = 0usize;
    let mut p4_log_n = Vec::new();
    let mut p4_rho_mean_ops = Vec::new();
    let mut p4_rho_mean_fmul = Vec::new();
    let mut p4_matvec_ops_28 = Vec::new();

    for (idx, &(ref cc, d_min_p)) in cold_curves.iter().take(p3b_curves_n).enumerate() {
        let curve = CurveFp {
            p: cc.p,
            a: cc.a,
            b: cc.b,
        };
        let mut sum_ops30 = 0.0f64;
        let mut sum_fmul = 0.0f64;
        let mut sum_steps = 0.0f64;
        let mut sum_wall = 0.0f64;
        for _ in 0..p4_rho_seeds {
            let k = rng_p4t.gen_range(2, cc.n - 1);
            let q = curve.mul(cc.g, k);
            let sol = solve_ec_pollard_rho_w16(&curve, cc.g, q, cc.n, &mut rng_p4w);
            p4_rho_total += 1;
            assert!(sol.verified && sol.k_rec == k);
            p4_rho_ver += 1;
            p4_max_peak_bytes = p4_max_peak_bytes.max(sol.peak_bytes);
            sum_ops30 += sol.ops30 as f64;
            sum_fmul += sol.fmul as f64;
            sum_steps += sol.steps as f64;
            sum_wall += sol.wall_ms;
        }
        let sf = p4_rho_seeds as f64;
        let mean_ops30 = sum_ops30 / sf;
        let mean_fmul = sum_fmul / sf;
        let mean_steps = sum_steps / sf;
        let mean_wall = sum_wall / sf;
        let matvec_floor = (d_min_p as f64) * (d_min_p as f64);
        let penalty_ratio = matvec_floor / mean_ops30;
        if matvec_floor > mean_ops30 {
            p4_matvec_beats_rho_count += 1;
        }

        p4_log_n.push((cc.n as f64).log2());
        p4_rho_mean_ops.push(mean_ops30.log2());
        p4_rho_mean_fmul.push(mean_fmul.log2());
        p4_matvec_ops_28.push(matvec_floor.log2());

        p4_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"d_min_fp\":{},\"rho_mean_ops30\":{:.2},\"rho_mean_fmul\":{:.2},\"rho_mean_steps\":{:.2},\"rho_mean_wall_ms\":{:.4},\"rho_peak_bytes\":{},\"matvec_ops_floor\":{:.1},\"matvec_over_rho_ratio\":{:.2}}}",
            idx, cc.bits, cc.p, cc.n, d_min_p, mean_ops30, mean_fmul, mean_steps, mean_wall, p4_max_peak_bytes, matvec_floor, penalty_ratio
        ));
    }

    let ols_p4_rho = ols_log2(&p4_log_n, &p4_rho_mean_ops);
    let ols_p4_rho_fmul = ols_log2(&p4_log_n, &p4_rho_mean_fmul);
    let ols_p4_matvec_28 = ols_log2(&p4_log_n, &p4_matvec_ops_28);
    let total_wall_s = total_t0.elapsed().as_secs_f64();

    // Format AUC and MI dictionaries
    let aucs_json = aucs
        .iter()
        .map(|(k, v)| format!("\"{}\":{:.6}", k, v))
        .collect::<Vec<_>>()
        .join(",");
    let mis_json = mis
        .iter()
        .map(|(k, v)| format!("\"{}\":{:.6}", k, v))
        .collect::<Vec<_>>()
        .join(",");

    let full_json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-MATRIX-GROUP-GL2-FAITHFUL-REP-DIM-EC-WALL-20261225\",\n",
            "  \"expspec_id\": \"EXP-PGLD-001\",\n",
            "  \"wall_s\": {:.4},\n",
            "  \"panel1_summary\": {{\n",
            "    \"total_primes\": {},\n",
            "    \"unipotent_verified\": {},\n",
            "    \"split_mw_ic_verified\": {},\n",
            "    \"split_rho_verified\": {},\n",
            "    \"nonsplit_mw_ic_verified\": {},\n",
            "    \"nonsplit_rho_verified\": {},\n",
            "    \"ols_unipotent_ops30\": {},\n",
            "    \"ols_split_mw_ic_ops30\": {},\n",
            "    \"ols_split_mw_ic_fmul\": {},\n",
            "    \"ols_split_rho_ops30\": {},\n",
            "    \"ols_nonsplit_mw_ic_ops30\": {},\n",
            "    \"ols_nonsplit_mw_ic_fmul\": {},\n",
            "    \"ols_nonsplit_rho_ops30\": {}\n",
            "  }},\n",
            "  \"panel2_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"faithful_curves\": {},\n",
            "    \"hom_total\": {},\n",
            "    \"hom_passed\": {},\n",
            "    \"det1_passed\": {},\n",
            "    \"k2_mw_ic_verified\": {},\n",
            "    \"k2_rho_verified\": {},\n",
            "    \"ols_k2_mw_ic_ops30\": {},\n",
            "    \"ols_k2_mw_ic_fmul\": {},\n",
            "    \"ols_k2_rho_ops30\": {}\n",
            "  }},\n",
            "  \"panel3a_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"no_div_gl_le32_count\": {},\n",
            "    \"aux_pairs_total\": {},\n",
            "    \"aux_le32_hits\": {},\n",
            "    \"min_d_min_fp\": {},\n",
            "    \"max_d_min_fp\": {},\n",
            "    \"median_d_min_over_n\": {:.6},\n",
            "    \"matvec_gt_sqrt_count\": {},\n",
            "    \"ols_d_min_fp\": {},\n",
            "    \"ols_matvec_floor\": {}\n",
            "  }},\n",
            "  \"panel3b_summary\": {{\n",
            "    \"cold_curves\": {},\n",
            "    \"total_cold_additions\": {},\n",
            "    \"gl2_rot_hom_hits\": {},\n",
            "    \"gl2_aff_hom_hits\": {},\n",
            "    \"gl3_weier_hom_hits\": {},\n",
            "    \"invariant_samples\": {},\n",
            "    \"min_auc\": {:.6},\n",
            "    \"max_auc\": {:.6},\n",
            "    \"max_mi_bc_bits\": {:.6},\n",
            "    \"aucs\": {{{}}},\n",
            "    \"mi_bc_bits\": {{{}}}\n",
            "  }},\n",
            "  \"panel4_summary\": {{\n",
            "    \"cold_curves\": {},\n",
            "    \"rho_total_solves\": {},\n",
            "    \"rho_verified\": {},\n",
            "    \"rho_max_peak_bytes\": {},\n",
            "    \"matvec_worse_than_rho_count\": {},\n",
            "    \"ols_cold_rho_ops30\": {},\n",
            "    \"ols_cold_rho_fmul\": {},\n",
            "    \"ols_matvec_floor_28\": {}\n",
            "  }},\n",
            "  \"panel1_rows\": [\n    {}\n  ],\n",
            "  \"panel2_rows\": [\n    {}\n  ],\n",
            "  \"panel3a_rows\": [\n    {}\n  ],\n",
            "  \"panel4_rows\": [\n    {}\n  ]\n",
            "}}\n"
        ),
        total_wall_s,
        p1_bits.len(), p1_unip_ver, p1_split_ic_ver, p1_split_rho_ver, p1_ns_ic_ver, p1_ns_rho_ver,
        fmt_ols(&ols_p1_unip), fmt_ols(&ols_p1_split_ic), fmt_ols(&ols_p1_split_ic_fmul), fmt_ols(&ols_p1_split_rho),
        fmt_ols(&ols_p1_ns_ic), fmt_ols(&ols_p1_ns_ic_fmul), fmt_ols(&ols_p1_ns_rho),
        p2_bits.len(), p2_faithful_curves, p2_hom_total, p2_hom_passed, p2_det1_passed, p2_mw_ver, p2_rho_ver,
        fmt_ols(&ols_p2_mw), fmt_ols(&ols_p2_mw_fmul), fmt_ols(&ols_p2_rho),
        p3_bits.len(), p3a_no_div_le32, p3a_aux_pairs_total, p3a_aux_le32_hits, min_dmin_fp, max_dmin_fp,
        median_dmin_over_n, p3a_matvec_gt_sqrt, fmt_ols(&ols_p3a_dmin), fmt_ols(&ols_p3a_matvec),
        p3b_curves_n, total_cold_additions, gl2_rot_hom_hits, gl2_aff_hom_hits, gl3_weier_hom_hits,
        lbl_parity.len(), min_auc, max_auc, max_mi_bc, aucs_json, mis_json,
        p3b_curves_n, p4_rho_total, p4_rho_ver, p4_max_peak_bytes, p4_matvec_beats_rho_count,
        fmt_ols(&ols_p4_rho), fmt_ols(&ols_p4_rho_fmul), fmt_ols(&ols_p4_matvec_28),
        p1_rows_json.join(",\n    "),
        p2_rows_json.join(",\n    "),
        p3a_rows_json.join(",\n    "),
        p4_rows_json.join(",\n    "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out parent dir");
    }
    fs::write(&out_path, full_json).expect("write results.json");

    println!(
        "Wave 89C complete in {:.3}s:\n\
         P1: unip={}/24 (slope {:.4}), split_ic={}/24 (slope {:.4} vs rho {:.4}), ns_ic={}/24 (slope {:.4} vs rho {:.4})\n\
         P2: hom={}/{}, det1={}/{}, k2_mw_ic={}/16 (slope {:.4} vs rho {:.4})\n\
         P3A: no_div_le32={}/32, d_min slope={:.4}, median d_min/N={:.4}, aux_le32={}/{}\n\
         P3B: adds={}, hom_hits=({},{},{}), AUC=[{:.4},{:.4}], max_MI_bc={:.6}\n\
         P4: cold_rho={}/{} (slope {:.4}, {} B RAM), matvec_floor slope={:.4} (worse on {}/28 & {}/32)",
        total_wall_s,
        p1_unip_ver, ols_p1_unip.slope,
        p1_split_ic_ver, ols_p1_split_ic.slope, ols_p1_split_rho.slope,
        p1_ns_ic_ver, ols_p1_ns_ic.slope, ols_p1_ns_rho.slope,
        p2_hom_passed, p2_hom_total, p2_det1_passed, p2_hom_total,
        p2_mw_ver, ols_p2_mw.slope, ols_p2_rho.slope,
        p3a_no_div_le32, ols_p3a_dmin.slope, median_dmin_over_n, p3a_aux_le32_hits, p3a_aux_pairs_total,
        total_cold_additions, gl2_rot_hom_hits, gl2_aff_hom_hits, gl3_weier_hom_hits, min_auc, max_auc, max_mi_bc,
        p4_rho_ver, p4_rho_total, ols_p4_rho.slope, p4_max_peak_bytes, ols_p3a_matvec.slope, p4_matvec_beats_rho_count, p3a_matvec_gt_sqrt,
    );
}
