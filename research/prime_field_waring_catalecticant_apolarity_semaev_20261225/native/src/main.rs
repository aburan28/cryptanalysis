#![forbid(unsafe_code)]

//! CLI runner for Wave 66B (`PRIME-WARING-CATALECTICANT-APOLARITY-SEMAEV-20261225`).
//! Reads immutable `SEEDS.json`, executes Panels 1A, 1B, 2A, 2B, 2C, and 3, and writes
//! exact reproducible metrics to `--out <results.json>`.

use prime_waring_cat_semaev::*;
use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("bad u64 for {}", key))
}

fn parse_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{}\"", key);
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().expect("bad u32 array elem"))
        .collect()
}

fn mean_f64(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        return 0.0;
    }
    xs.iter().sum::<f64>() / (xs.len() as f64)
}

fn std_f64(xs: &[f64]) -> f64 {
    if xs.len() <= 1 {
        return 0.0;
    }
    let m = mean_f64(xs);
    let var = xs.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / ((xs.len() - 1) as f64);
    var.sqrt()
}

fn z_score(obs: f64, null_mean: f64, null_std: f64) -> f64 {
    if null_std < 1e-12 {
        if (obs - null_mean).abs() < 1e-12 {
            0.0
        } else {
            (obs - null_mean).signum() * 999.0
        }
    } else {
        (obs - null_mean) / null_std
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
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown argument: {}", other),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");

    // Parse streams & parameters from immutable SEEDS.json
    let s_p1a = parse_u64_field(&seeds_text, "panel1a_planted_quartics");
    let s_p1b = parse_u64_field(&seeds_text, "panel1b_singular_curves");
    let s_p2_curves = parse_u64_field(&seeds_text, "panel2_smooth_curves");
    let s_p2_s3 = parse_u64_field(&seeds_text, "panel2_points_s3");
    let s_p2_s4 = parse_u64_field(&seeds_text, "panel2_points_s4");
    let s_p3_curves = parse_u64_field(&seeds_text, "panel3_curves");
    let s_p3_fb = parse_u64_field(&seeds_text, "panel3_factor_bases");
    let s_p3_null = parse_u64_field(&seeds_text, "panel3_null_models");
    let s_p3_rho_t = parse_u64_field(&seeds_text, "panel3_rho_targets");
    let s_p3_rho_w = parse_u64_field(&seeds_text, "panel3_rho_walks");

    let p1a_ranks = parse_u32_array(&seeds_text, "ranks");
    let p1a_per_rank = parse_u64_field(&seeds_text, "instances_per_rank") as usize;
    let p1a_bits = parse_u32_array(&seeds_text, "prime_bits");
    let p1b_bits = parse_u32_array(&seeds_text, "panel1b_prime_bits");
    let p1b_pts = parse_u64_field(&seeds_text, "generic_points_per_curve") as usize;
    let p2_bits = parse_u32_array(&seeds_text, "panel2_curve_bits");
    let p2_s3_pts = parse_u64_field(&seeds_text, "s3_points_per_curve") as usize;
    let p2_s4_sym_pts = parse_u64_field(&seeds_text, "s4_sym_points_per_curve") as usize;
    let p2_s4_raw_pts = parse_u64_field(&seeds_text, "s4_raw_points_per_curve") as usize;
    let p3_bits = parse_u32_array(&seeds_text, "panel3_curve_bits");
    let p3_fb_sizes: Vec<usize> = parse_u32_array(&seeds_text, "factor_base_sizes")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let p3_null_trials = parse_u64_field(&seeds_text, "null_trials_per_instance") as usize;
    let p3_rho_per_curve = parse_u64_field(&seeds_text, "rho_targets_per_panel2_curve") as usize;

    // ========================================================================
    // PANEL 1A: Planted Waring-Rank-r Ternary Quartics & Blind Apolarity Recovery
    // ========================================================================
    let mut rng_p1a = SplitMix64::new(s_p1a);
    let mut p1a_total = 0usize;
    let mut p1a_rank_exact = 0usize;
    let mut p1a_rec_total = 0usize;
    let mut p1a_rec_exact_forms = 0usize;
    let mut p1a_rec_exact_poly = 0usize;
    let mut p1a_by_rank_json = Vec::new();

    for &r_u32 in &p1a_ranks {
        let r = r_u32 as usize;
        let mut r_rank_ok = 0usize;
        let mut r_rec_ok = 0usize;
        for inst in 0..p1a_per_rank {
            let bits = p1a_bits[inst % p1a_bits.len()];
            let p = sample_prime(&mut rng_p1a, bits);
            // Sample r general-position affine linear forms (u_i X1 + v_i X2 + Z) with nonzero weights
            let mut planted = Vec::with_capacity(r);
            loop {
                planted.clear();
                let mut v_mat = Vec::with_capacity(r);
                let mut lin_mat = Vec::with_capacity(r);
                for _ in 0..r {
                    let u = rng_p1a.gen_range(p);
                    let v = rng_p1a.gen_range(p);
                    let c = rng_p1a.gen_nonzero(p);
                    planted.push((u, v, c));
                    v_mat.push(veronese2_tern(u, v, p).to_vec());
                    lin_mat.push(vec![1, u, v]);
                }
                let ok_veronese = fp_rank(&v_mat, p) == r;
                let ok_lin = if r <= 3 { fp_rank(&lin_mat, p) == r } else { true };
                if ok_veronese && ok_lin {
                    break;
                }
            }
            planted.sort_unstable();
            let coeffs = expand_planted_ternary_quartic(&planted, p);
            let cat6 = cat22_ternary(&coeffs, p);
            let obs_rank = fp_rank(&cat6, p);
            p1a_total += 1;
            if obs_rank == r {
                p1a_rank_exact += 1;
                r_rank_ok += 1;
            }
            if r <= 3 {
                p1a_rec_total += 1;
                if let Some(rec) = blind_apolarity_recover_r123(&coeffs, p, &mut rng_p1a) {
                    let recon = expand_planted_ternary_quartic(&rec, p);
                    if recon == coeffs {
                        p1a_rec_exact_poly += 1;
                    }
                    if rec == planted {
                        p1a_rec_exact_forms += 1;
                        r_rec_ok += 1;
                    }
                }
            }
        }
        p1a_by_rank_json.push(format!(
            "{{\"rank\":{},\"instances\":{},\"exact_cat22_rank\":{},\"apolarity_recovered\":{}}}",
            r,
            p1a_per_rank,
            r_rank_ok,
            if r <= 3 { r_rec_ok as i64 } else { -1 }
        ));
    }

    // ========================================================================
    // PANEL 1B: Singular Curves (Delta = 0) & Special-j Controls (16 Primes)
    // ========================================================================
    let mut rng_p1b = SplitMix64::new(s_p1b);
    let mut p1b_cusp_q10_ranks = Vec::new();
    let mut p1b_nodal_q10_ranks = Vec::new();
    let mut p1b_j0_q10_ranks = Vec::new();
    let mut p1b_j1728_q10_ranks = Vec::new();
    let mut p1b_smooth_q10_ranks = Vec::new();
    let mut p1b_cusp_sing_t6_ranks = Vec::new();
    let mut p1b_nodal_sing_t6_ranks = Vec::new();
    let mut p1b_cusp_gen_t6_full = 0usize;
    let mut p1b_nodal_gen_t6_full = 0usize;
    let mut p1b_cusp_s4sym_ranks = Vec::new();
    let mut p1b_nodal_s4sym_ranks = Vec::new();
    let mut p1b_det10_parity_ok = 0usize;
    let mut p1b_det10_total = 0usize;

    for &bits in &p1b_bits {
        let p = sample_prime(&mut rng_p1b, bits);
        let c_node = rng_p1b.gen_nonzero(p);
        let c2 = mul_mod(c_node, c_node, p);
        let c3 = mul_mod(c2, c_node, p);
        let a_nodal = neg_mod(mul_mod(3, c2, p), p);
        let b_nodal = mul_mod(2, c3, p);
        let b_j0 = rng_p1b.gen_nonzero(p);
        let a_j1728 = rng_p1b.gen_nonzero(p);
        let (a_sm, b_sm) = loop {
            let a = rng_p1b.gen_nonzero(p);
            let b = rng_p1b.gen_nonzero(p);
            let tmp = EcCurve { p, a, b, order: 0 };
            if tmp.discriminant_norm() != 0 {
                break (a, b);
            }
        };

        let cases = [
            (0u64, 0u64, 0usize),         // cuspidal
            (a_nodal, b_nodal, 1usize),   // nodal
            (0u64, b_j0, 2usize),         // j = 0 smooth
            (a_j1728, 0u64, 3usize),      // j = 1728 smooth
            (a_sm, b_sm, 4usize),         // generic smooth
        ];
        for (a, b, tag) in cases {
            let q4 = semaev_s3_quaternary_quartic(a, b, p);
            let cat10 = cat22_quaternary(&q4, p);
            let rr = fp_rref(&cat10, p);
            let det_closed = det_cat22_s3_quaternary_closed(a, b, p);
            p1b_det10_total += 1;
            if rr.det == Some(det_closed) {
                p1b_det10_parity_ok += 1;
            }
            match tag {
                0 => p1b_cusp_q10_ranks.push(rr.rank),
                1 => p1b_nodal_q10_ranks.push(rr.rank),
                2 => p1b_j0_q10_ranks.push(rr.rank),
                3 => p1b_j1728_q10_ranks.push(rr.rank),
                _ => p1b_smooth_q10_ranks.push(rr.rank),
            }
        }

        // 6x6 at exact singular points xQ = 0 (cusp) and xQ = c (node)
        let t6_cusp_sing = cat22_ternary(&semaev_s3_ternary_quartic(0, 0, 0, p), p);
        p1b_cusp_sing_t6_ranks.push(fp_rank(&t6_cusp_sing, p));
        let t6_nodal_sing = cat22_ternary(&semaev_s3_ternary_quartic(a_nodal, b_nodal, c_node, p), p);
        p1b_nodal_sing_t6_ranks.push(fp_rank(&t6_nodal_sing, p));

        // 10x10 S4^{sym} at generic non-singular xQ for cuspidal and nodal
        let xq_gen = loop {
            let x = rng_p1b.gen_nonzero(p);
            if x != c_node && x != neg_mod(c_node, p) {
                break x;
            }
        };
        let s4_cusp = cat22_quaternary(&semaev_s4_sym_quartic(0, 0, xq_gen, p), p);
        p1b_cusp_s4sym_ranks.push(fp_rank(&s4_cusp, p));
        let s4_nodal = cat22_quaternary(&semaev_s4_sym_quartic(a_nodal, b_nodal, xq_gen, p), p);
        p1b_nodal_s4sym_ranks.push(fp_rank(&s4_nodal, p));

        // Generic xQ points for cuspidal & nodal 6x6
        for _ in 0..p1b_pts {
            let x = rng_p1b.gen_nonzero(p);
            let rk_c = fp_rank(&cat22_ternary(&semaev_s3_ternary_quartic(0, 0, x, p), p), p);
            if rk_c == 6 {
                p1b_cusp_gen_t6_full += 1;
            }
            let rk_n = fp_rank(
                &cat22_ternary(&semaev_s3_ternary_quartic(a_nodal, b_nodal, x, p), p),
                p,
            );
            if rk_n == 6 {
                p1b_nodal_gen_t6_full += 1;
            }
        }
    }

    // ========================================================================
    // PANEL 2: Smooth Prime-Order E(F_p) Exact Catalecticant & Determinant Spectrum
    // ========================================================================
    let mut rng_p2c = SplitMix64::new(s_p2_curves);
    let mut rng_p2s3 = SplitMix64::new(s_p2_s3);
    let mut rng_p2s4 = SplitMix64::new(s_p2_s4);

    let mut p2_curves = Vec::with_capacity(p2_bits.len());
    for &bits in &p2_bits {
        p2_curves.push(sample_prime_order_curve(&mut rng_p2c, bits));
    }

    let mut p2a_total_pts = 0usize;
    let mut p2a_det_exact = 0usize;
    let mut p2a_rank6 = 0usize;
    let mut p2a_rank5 = 0usize;
    let mut p2a_rank_lt5 = 0usize;

    let mut p2b_total_curves = 0usize;
    let mut p2b_det_exact = 0usize;
    let mut p2b_rank10 = 0usize;

    let mut p2c_s4sym_total = 0usize;
    let mut p2c_s4sym_rank9 = 0usize;
    let mut p2c_s4sym_rank_lt9 = 0usize;
    let mut p2c_s4sym_triple_ok = 0usize;

    let mut p2c_raw_total = 0usize;
    let mut p2c_raw_c48_full35 = 0usize;
    let mut p2c_raw_c57_full53 = 0usize;
    let mut p2c_raw_c66_full72 = 0usize;
    let mut p2c_raw_c66_min_rank = usize::MAX;

    let mut p2_curve_rows_json = Vec::new();

    for (cid, &(curve, _g)) in p2_curves.iter().enumerate() {
        let p = curve.p;

        // 2B: 10x10 quaternary tilde_S3(X1, X2, X3, Z)
        let q4 = semaev_s3_quaternary_quartic(curve.a, curve.b, p);
        let cat10 = cat22_quaternary(&q4, p);
        let rr10 = fp_rref(&cat10, p);
        let det10_closed = det_cat22_s3_quaternary_closed(curve.a, curve.b, p);
        p2b_total_curves += 1;
        if rr10.det == Some(det10_closed) {
            p2b_det_exact += 1;
        }
        if rr10.rank == 10 {
            p2b_rank10 += 1;
        }

        // 2A: 512 distinct curve abscissas xQ per curve -> 6x6 Cat_{2,2}
        let mut used_x = HashSet::with_capacity(p2_s3_pts * 2);
        let mut xs_curve = Vec::with_capacity(p2_s3_pts);
        while xs_curve.len() < p2_s3_pts {
            let pt = curve.random_point(&mut rng_p2s3);
            if let EcPoint::Affine(x, _) = pt {
                if used_x.insert(x) {
                    xs_curve.push(x);
                }
            }
        }
        let mut c_rank6 = 0usize;
        let mut c_det_ok = 0usize;
        for &xq in &xs_curve {
            let t4 = semaev_s3_ternary_quartic(curve.a, curve.b, xq, p);
            let cat6 = cat22_ternary(&t4, p);
            let rr6 = fp_rref(&cat6, p);
            let det6_closed = det_cat22_s3_ternary_closed(curve.a, curve.b, xq, p);
            p2a_total_pts += 1;
            if rr6.det == Some(det6_closed) {
                p2a_det_exact += 1;
                c_det_ok += 1;
            }
            match rr6.rank {
                6 => {
                    p2a_rank6 += 1;
                    c_rank6 += 1;
                }
                5 => p2a_rank5 += 1,
                _ => p2a_rank_lt5 += 1,
            }
        }

        // 2C(i): 64 targets xQ -> 10x10 Cat_{2,2}(tilde_S4^{sym}) + universal triple-point annihilator
        let mut c_s4sym_rk9 = 0usize;
        let mut c_s4sym_trip = 0usize;
        for &xq in xs_curve.iter().take(p2_s4_sym_pts) {
            let s4 = semaev_s4_sym_quartic(curve.a, curve.b, xq, p);
            let cat_s4 = cat22_quaternary(&s4, p);
            let rk = fp_rank(&cat_s4, p);
            let u = s4_sym_triple_point(curve.a, curve.b, xq, p);
            let w = differential_square_quat(&u, p);
            let prod = fp_mat_vec(&cat_s4, &w, p);
            let ann_ok = prod.iter().all(|&v| v == 0) && w.iter().any(|&v| v != 0);
            p2c_s4sym_total += 1;
            if ann_ok {
                p2c_s4sym_triple_ok += 1;
                c_s4sym_trip += 1;
            }
            if rk == 9 {
                p2c_s4sym_rank9 += 1;
                c_s4sym_rk9 += 1;
            } else {
                p2c_s4sym_rank_lt9 += 1;
            }
        }

        // 2C(ii): 2 targets xQ -> Raw degree-12 tilde_S4 Cat_{4,8}, Cat_{5,7}, Cat_{6,6}
        let mut c_raw_c66_ranks = Vec::with_capacity(p2_s4_raw_pts);
        for _ in 0..p2_s4_raw_pts {
            let pt = curve.random_point(&mut rng_p2s4);
            let EcPoint::Affine(xq, _) = pt else {
                continue;
            };
            let raw = semaev_s4_raw_deg12(curve.a, curve.b, xq, p);
            let (_, _, _, r48) = cat_rank_raw_s4_deg12(&raw, 4, p);
            let (_, _, _, r57) = cat_rank_raw_s4_deg12(&raw, 5, p);
            let (_, _, _, r66) = cat_rank_raw_s4_deg12(&raw, 6, p);
            p2c_raw_total += 1;
            if r48 == 35 {
                p2c_raw_c48_full35 += 1;
            }
            if r57 == 53 {
                p2c_raw_c57_full53 += 1;
            }
            if r66 == 72 {
                p2c_raw_c66_full72 += 1;
            }
            if r66 < p2c_raw_c66_min_rank {
                p2c_raw_c66_min_rank = r66;
            }
            c_raw_c66_ranks.push(r66);
        }

        p2_curve_rows_json.push(format!(
            "{{\"id\":{},\"bits\":{},\"p\":{},\"order\":{},\"a\":{},\"b\":{},\"q10_rank\":{},\"t6_rank6\":{},\"t6_det_exact\":{},\"s4sym_rank9\":{},\"s4sym_triple_ok\":{},\"s4raw_c66_min\":{}}}",
            cid,
            p2_bits[cid],
            p,
            curve.order,
            curve.a,
            curve.b,
            rr10.rank,
            c_rank6,
            c_det_ok,
            c_s4sym_rk9,
            c_s4sym_trip,
            c_raw_c66_ranks.iter().copied().min().unwrap_or(0)
        ));
    }

    // ========================================================================
    // PANEL 3: Polynomial-Value Rank (3) vs Zero-Indicator Rank (Theta(|B|))
    //          + 64/64 Verified W=16 Pollard Rho Baseline
    // ========================================================================
    let mut rng_p3c = SplitMix64::new(s_p3_curves);
    let mut rng_p3fb = SplitMix64::new(s_p3_fb);
    let mut rng_p3null = SplitMix64::new(s_p3_null);
    let mut rng_rho_t = SplitMix64::new(s_p3_rho_t);
    let mut rng_rho_w = SplitMix64::new(s_p3_rho_w);

    let mut p3_curves = Vec::with_capacity(p3_bits.len());
    for &bits in &p3_bits {
        p3_curves.push(sample_prime_order_curve(&mut rng_p3c, bits));
    }

    let mut p3_total_grids = 0usize;
    let mut p3_v_rank3_exact = 0usize;
    let mut p3_size_summaries_json = Vec::new();
    let mut p3_max_abs_z = 0.0f64;

    for &fb_size in &p3_fb_sizes {
        let mut v_ranks = Vec::new();
        let mut z_fp_ranks = Vec::new();
        let mut z_svd_ranks = Vec::new();
        let mut z_null_fp_means = Vec::new();
        let mut z_null_svd_means = Vec::new();
        let mut r_fp_ranks = Vec::new();
        let mut r_svd_ranks = Vec::new();
        let mut r_null_fp_means = Vec::new();
        let mut r_null_svd_means = Vec::new();

        for &(curve, _g) in &p3_curves {
            let p = curve.p;

            // (a) Paired grid V_{i,j} vs Z_{i,j}
            let q_pt = loop {
                let pt = curve.random_point(&mut rng_p3fb);
                if let EcPoint::Affine(_, y) = pt {
                    if y != 0 {
                        break pt;
                    }
                }
            };
            let EcPoint::Affine(xq, _) = q_pt else { unreachable!() };
            let xs_paired = sample_q_paired_basis(&curve, q_pt, fb_size, &mut rng_p3fb);
            let mut v_mat = vec![vec![0u64; fb_size]; fb_size];
            let mut z_mat = vec![vec![0u64; fb_size]; fb_size];
            let mut z_ones = 0usize;
            for i in 0..fb_size {
                for j in 0..fb_size {
                    let val = semaev_s3_eval(curve.a, curve.b, xs_paired[i], xs_paired[j], xq, p);
                    v_mat[i][j] = val;
                    if val == 0 {
                        z_mat[i][j] = 1;
                        z_ones += 1;
                    }
                }
            }
            let v_rk = fp_rank(&v_mat, p);
            p3_total_grids += 1;
            if v_rk == 3 {
                p3_v_rank3_exact += 1;
            }
            let z_fp_rk = fp_rank(&z_mat, p);
            let z_svd_rk = real_svd_effective_rank(&binary_to_f64(&z_mat));
            v_ranks.push(v_rk as f64);
            z_fp_ranks.push(z_fp_rk as f64);
            z_svd_ranks.push(z_svd_rk);

            let extra_pairs = z_ones.saturating_sub(fb_size) / 2;
            let mut null_z_fp = Vec::with_capacity(p3_null_trials);
            let mut null_z_svd = Vec::with_capacity(p3_null_trials);
            for _ in 0..p3_null_trials {
                let nm = sample_random_involution_matrix(fb_size, extra_pairs, &mut rng_p3null);
                null_z_fp.push(fp_rank(&nm, p) as f64);
                null_z_svd.push(real_svd_effective_rank(&binary_to_f64(&nm)));
            }
            z_null_fp_means.push(mean_f64(&null_z_fp));
            z_null_svd_means.push(mean_f64(&null_z_svd));

            // (b) Uniform factor base B -> target-indexed relation matrix R_{q, i}
            let fb_pts = sample_uniform_factor_base(&curve, fb_size, &mut rng_p3fb);
            let fb_xs: Vec<u64> = fb_pts
                .iter()
                .map(|&pt| match pt {
                    EcPoint::Affine(x, _) => x,
                    EcPoint::Infinity => unreachable!(),
                })
                .collect();
            let mut r_mat = vec![vec![0u64; fb_size]; fb_size];
            let mut r_row_weights = Vec::with_capacity(fb_size);
            let mut used_qt = HashSet::with_capacity(fb_size * 2);
            for r_row in &mut r_mat {
                let (qt_x, _a_idx, _b_idx) = loop {
                    let a_idx = rng_p3fb.gen_range(fb_size as u64) as usize;
                    let mut b_idx = rng_p3fb.gen_range((fb_size - 1) as u64) as usize;
                    if b_idx >= a_idx {
                        b_idx += 1;
                    }
                    let sum_pt = curve.add(fb_pts[a_idx], fb_pts[b_idx]);
                    if let EcPoint::Affine(qx, _) = sum_pt {
                        if used_qt.insert(qx) {
                            break (qx, a_idx, b_idx);
                        }
                    }
                };
                let mut rw = 0usize;
                for i in 0..fb_size {
                    let mut hit = false;
                    for j in 0..fb_size {
                        if i != j
                            && semaev_s3_eval(curve.a, curve.b, fb_xs[i], fb_xs[j], qt_x, p) == 0
                        {
                            hit = true;
                            break;
                        }
                    }
                    if hit {
                        r_row[i] = 1;
                        rw += 1;
                    }
                }
                r_row_weights.push(rw);
            }
            let r_fp_rk = fp_rank(&r_mat, p);
            let r_svd_rk = real_svd_effective_rank(&binary_to_f64(&r_mat));
            r_fp_ranks.push(r_fp_rk as f64);
            r_svd_ranks.push(r_svd_rk);

            let mut null_r_fp = Vec::with_capacity(p3_null_trials);
            let mut null_r_svd = Vec::with_capacity(p3_null_trials);
            for _ in 0..p3_null_trials {
                let nm = sample_random_2sparse_matrix(&r_row_weights, fb_size, &mut rng_p3null);
                null_r_fp.push(fp_rank(&nm, p) as f64);
                null_r_svd.push(real_svd_effective_rank(&binary_to_f64(&nm)));
            }
            r_null_fp_means.push(mean_f64(&null_r_fp));
            r_null_svd_means.push(mean_f64(&null_r_svd));
        }

        // Compute cohort-level Z-scores (mean observed vs matched null across the 24 curves)
        let z_fp_obs = mean_f64(&z_fp_ranks);
        let z_fp_null = mean_f64(&z_null_fp_means);
        let z_fp_diff: Vec<f64> = z_fp_ranks
            .iter()
            .zip(z_null_fp_means.iter())
            .map(|(a, b)| a - b)
            .collect();
        let z_fp_se = std_f64(&z_fp_diff) / (z_fp_diff.len() as f64).sqrt();
        let z_fp_z = z_score(mean_f64(&z_fp_diff), 0.0, z_fp_se);

        let z_svd_obs = mean_f64(&z_svd_ranks);
        let z_svd_null = mean_f64(&z_null_svd_means);
        let z_svd_diff: Vec<f64> = z_svd_ranks
            .iter()
            .zip(z_null_svd_means.iter())
            .map(|(a, b)| a - b)
            .collect();
        let z_svd_se = std_f64(&z_svd_diff) / (z_svd_diff.len() as f64).sqrt();
        let z_svd_z = z_score(mean_f64(&z_svd_diff), 0.0, z_svd_se);

        let r_fp_obs = mean_f64(&r_fp_ranks);
        let r_fp_null = mean_f64(&r_null_fp_means);
        let r_fp_diff: Vec<f64> = r_fp_ranks
            .iter()
            .zip(r_null_fp_means.iter())
            .map(|(a, b)| a - b)
            .collect();
        let r_fp_se = std_f64(&r_fp_diff) / (r_fp_diff.len() as f64).sqrt();
        let r_fp_z = z_score(mean_f64(&r_fp_diff), 0.0, r_fp_se);

        let r_svd_obs = mean_f64(&r_svd_ranks);
        let r_svd_null = mean_f64(&r_null_svd_means);
        let r_svd_diff: Vec<f64> = r_svd_ranks
            .iter()
            .zip(r_null_svd_means.iter())
            .map(|(a, b)| a - b)
            .collect();
        let r_svd_se = std_f64(&r_svd_diff) / (r_svd_diff.len() as f64).sqrt();
        let r_svd_z = z_score(mean_f64(&r_svd_diff), 0.0, r_svd_se);

        for &zval in &[z_fp_z.abs(), z_svd_z.abs(), r_fp_z.abs(), r_svd_z.abs()] {
            if zval > p3_max_abs_z {
                p3_max_abs_z = zval;
            }
        }

        p3_size_summaries_json.push(format!(
            concat!(
                "{{\"fb_size\":{},\"curves\":{},\"v_mean_fp_rank\":{:.4},",
                "\"z_mean_fp_rank\":{:.4},\"z_null_fp_rank\":{:.4},\"z_fp_z\":{:.4},",
                "\"z_mean_svd_eff\":{:.4},\"z_null_svd_eff\":{:.4},\"z_svd_z\":{:.4},",
                "\"r_mean_fp_rank\":{:.4},\"r_null_fp_rank\":{:.4},\"r_fp_z\":{:.4},",
                "\"r_mean_svd_eff\":{:.4},\"r_null_svd_eff\":{:.4},\"r_svd_z\":{:.4}}}"
            ),
            fb_size,
            p3_curves.len(),
            mean_f64(&v_ranks),
            z_fp_obs,
            z_fp_null,
            z_fp_z,
            z_svd_obs,
            z_svd_null,
            z_svd_z,
            r_fp_obs,
            r_fp_null,
            r_fp_z,
            r_svd_obs,
            r_svd_null,
            r_svd_z
        ));
    }

    // Matched W=16 Pollard rho baseline across all 32 Panel 2 prime-order curves (2 targets each = 64/64)
    let mut rho_total = 0usize;
    let mut rho_verified = 0usize;
    let mut rho_restarts_total = 0u64;
    let mut rho_s_vals = Vec::new();

    for &(curve, g) in &p2_curves {
        let sqrt_n = (curve.order as f64).sqrt();
        for _ in 0..p3_rho_per_curve {
            let k_secret = 2 + rng_rho_t.gen_range(curve.order - 3);
            let q = curve.scalar_mul(g, k_secret);
            let res = pollard_rho_w16(&curve, g, q, &mut rng_rho_w);
            rho_total += 1;
            if res.verified && res.k_recovered == k_secret {
                rho_verified += 1;
            }
            rho_restarts_total += res.restarts as u64;
            rho_s_vals.push((res.steps as f64) / sqrt_n);
        }
    }

    let wall_s = t0.elapsed().as_secs_f64();

    // Emit structured JSON
    let out_json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-WARING-CATALECTICANT-APOLARITY-SEMAEV-20261225\",\n",
            "  \"wall_s\": {:.4},\n",
            "  \"panel1a_summary\": {{\n",
            "    \"total_quartics\": {},\n",
            "    \"exact_cat22_rank_matches\": {},\n",
            "    \"apolarity_r123_total\": {},\n",
            "    \"apolarity_exact_forms\": {},\n",
            "    \"apolarity_exact_poly\": {},\n",
            "    \"by_rank\": [{}]\n",
            "  }},\n",
            "  \"panel1b_summary\": {{\n",
            "    \"primes\": {},\n",
            "    \"det10_parity_exact\": {},\n",
            "    \"det10_parity_total\": {},\n",
            "    \"cuspidal_q10_rank_min\": {},\n",
            "    \"cuspidal_q10_rank_max\": {},\n",
            "    \"nodal_q10_rank_min\": {},\n",
            "    \"nodal_q10_rank_max\": {},\n",
            "    \"j0_q10_rank_min\": {},\n",
            "    \"j0_q10_rank_max\": {},\n",
            "    \"j1728_q10_rank_min\": {},\n",
            "    \"j1728_q10_rank_max\": {},\n",
            "    \"smooth_q10_rank_min\": {},\n",
            "    \"smooth_q10_rank_max\": {},\n",
            "    \"cuspidal_sing_t6_rank_min\": {},\n",
            "    \"cuspidal_sing_t6_rank_max\": {},\n",
            "    \"nodal_sing_t6_rank_min\": {},\n",
            "    \"nodal_sing_t6_rank_max\": {},\n",
            "    \"cuspidal_s4sym_rank_min\": {},\n",
            "    \"cuspidal_s4sym_rank_max\": {},\n",
            "    \"nodal_s4sym_rank_min\": {},\n",
            "    \"nodal_s4sym_rank_max\": {},\n",
            "    \"cuspidal_generic_t6_full\": {},\n",
            "    \"nodal_generic_t6_full\": {},\n",
            "    \"generic_t6_total\": {}\n",
            "  }},\n",
            "  \"panel2_summary\": {{\n",
            "    \"curves\": {},\n",
            "    \"p2a_total_points\": {},\n",
            "    \"p2a_det6_exact\": {},\n",
            "    \"p2a_rank6_count\": {},\n",
            "    \"p2a_rank5_count\": {},\n",
            "    \"p2a_rank_lt5_count\": {},\n",
            "    \"p2a_rank6_fraction\": {:.6},\n",
            "    \"p2b_total_curves\": {},\n",
            "    \"p2b_det10_exact\": {},\n",
            "    \"p2b_rank10_count\": {},\n",
            "    \"p2c_s4sym_total\": {},\n",
            "    \"p2c_s4sym_rank9_count\": {},\n",
            "    \"p2c_s4sym_rank_lt9_count\": {},\n",
            "    \"p2c_s4sym_rank9_fraction\": {:.6},\n",
            "    \"p2c_s4sym_triple_annihilator_exact\": {},\n",
            "    \"p2c_raw_total\": {},\n",
            "    \"p2c_raw_cat48_full35\": {},\n",
            "    \"p2c_raw_cat57_full53\": {},\n",
            "    \"p2c_raw_cat66_full72\": {},\n",
            "    \"p2c_raw_cat66_min_rank\": {}\n",
            "  }},\n",
            "  \"panel2_curves\": [\n    {}\n  ],\n",
            "  \"panel3_summary\": {{\n",
            "    \"curves\": {},\n",
            "    \"total_grids\": {},\n",
            "    \"v_rank3_exact\": {},\n",
            "    \"max_abs_null_z\": {:.4},\n",
            "    \"rho_total\": {},\n",
            "    \"rho_verified\": {},\n",
            "    \"rho_restarts\": {},\n",
            "    \"rho_mean_s\": {:.4},\n",
            "    \"rho_std_s\": {:.4}\n",
            "  }},\n",
            "  \"panel3_by_fb_size\": [\n    {}\n  ]\n",
            "}}\n"
        ),
        wall_s,
        p1a_total,
        p1a_rank_exact,
        p1a_rec_total,
        p1a_rec_exact_forms,
        p1a_rec_exact_poly,
        p1a_by_rank_json.join(", "),
        p1b_bits.len(),
        p1b_det10_parity_ok,
        p1b_det10_total,
        p1b_cusp_q10_ranks.iter().copied().min().unwrap_or(0),
        p1b_cusp_q10_ranks.iter().copied().max().unwrap_or(0),
        p1b_nodal_q10_ranks.iter().copied().min().unwrap_or(0),
        p1b_nodal_q10_ranks.iter().copied().max().unwrap_or(0),
        p1b_j0_q10_ranks.iter().copied().min().unwrap_or(0),
        p1b_j0_q10_ranks.iter().copied().max().unwrap_or(0),
        p1b_j1728_q10_ranks.iter().copied().min().unwrap_or(0),
        p1b_j1728_q10_ranks.iter().copied().max().unwrap_or(0),
        p1b_smooth_q10_ranks.iter().copied().min().unwrap_or(0),
        p1b_smooth_q10_ranks.iter().copied().max().unwrap_or(0),
        p1b_cusp_sing_t6_ranks.iter().copied().min().unwrap_or(0),
        p1b_cusp_sing_t6_ranks.iter().copied().max().unwrap_or(0),
        p1b_nodal_sing_t6_ranks.iter().copied().min().unwrap_or(0),
        p1b_nodal_sing_t6_ranks.iter().copied().max().unwrap_or(0),
        p1b_cusp_s4sym_ranks.iter().copied().min().unwrap_or(0),
        p1b_cusp_s4sym_ranks.iter().copied().max().unwrap_or(0),
        p1b_nodal_s4sym_ranks.iter().copied().min().unwrap_or(0),
        p1b_nodal_s4sym_ranks.iter().copied().max().unwrap_or(0),
        p1b_cusp_gen_t6_full,
        p1b_nodal_gen_t6_full,
        p1b_bits.len() * p1b_pts,
        p2_curves.len(),
        p2a_total_pts,
        p2a_det_exact,
        p2a_rank6,
        p2a_rank5,
        p2a_rank_lt5,
        (p2a_rank6 as f64) / (p2a_total_pts as f64),
        p2b_total_curves,
        p2b_det_exact,
        p2b_rank10,
        p2c_s4sym_total,
        p2c_s4sym_rank9,
        p2c_s4sym_rank_lt9,
        (p2c_s4sym_rank9 as f64) / (p2c_s4sym_total as f64),
        p2c_s4sym_triple_ok,
        p2c_raw_total,
        p2c_raw_c48_full35,
        p2c_raw_c57_full53,
        p2c_raw_c66_full72,
        p2c_raw_c66_min_rank,
        p2_curve_rows_json.join(",\n    "),
        p3_curves.len(),
        p3_total_grids,
        p3_v_rank3_exact,
        p3_max_abs_z,
        rho_total,
        rho_verified,
        rho_restarts_total,
        mean_f64(&rho_s_vals),
        std_f64(&rho_s_vals),
        p3_size_summaries_json.join(",\n    ")
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_path, out_json).expect("failed to write results.json");
    println!(
        "Wave 66B complete in {:.3}s | P1A: {}/{} rank, {}/{} apolarity | P2A: {}/{} rank6 ({}/{} det) | P2B: {}/{} rank10 | P2C: {}/{} S4sym rk9 ({}/{} triple), {}/{} raw C66=72 | P3: {}/{} V=3, max|Z|={:.2}, {}/{} rho",
        wall_s,
        p1a_rank_exact,
        p1a_total,
        p1a_rec_exact_forms,
        p1a_rec_total,
        p2a_rank6,
        p2a_total_pts,
        p2a_det_exact,
        p2a_total_pts,
        p2b_rank10,
        p2b_total_curves,
        p2c_s4sym_rank9,
        p2c_s4sym_total,
        p2c_s4sym_triple_ok,
        p2c_s4sym_total,
        p2c_raw_c66_full72,
        p2c_raw_total,
        p3_v_rank3_exact,
        p3_total_grids,
        p3_max_abs_z,
        rho_verified,
        rho_total
    );
}
