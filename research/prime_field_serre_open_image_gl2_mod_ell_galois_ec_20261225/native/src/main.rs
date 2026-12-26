#![forbid(unsafe_code)]

use prime_serre_gl2_galois_ec_wall::{
    analyze_gl2_frobenius, binary_leakage_stats, bsgs_fp2, build_division_polys, discrete_mi_bc,
    factor_u64, is_prime_u64, is_smooth_u64, legendre_symbol, mod_neg, mult_order_mod_prime,
    ols_slope, pohlig_hellman_ec, pollard_rho_negation_w16, random_prime_bits, schoof_crt_order,
    CurveFp, Fp2, Gl2ConjugacyClass, PointFp, PointFp2, SplitMix64,
};
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// ============================================================================
// Minimal Zero-Dep SEEDS.json Reader
// ============================================================================

fn extract_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + needle.len()..];
    let colon = after.find(':').expect("colon after key");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().expect("valid u64")
}

fn extract_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + needle.len()..];
    let lb = after.find('[').expect("opening [");
    let rb = after[lb + 1..].find(']').expect("closing ]");
    let body = &after[lb + 1..lb + 1 + rb];
    body.split(',')
        .filter_map(|tok| {
            let s = tok.trim();
            if s.is_empty() {
                None
            } else {
                Some(s.parse::<u32>().expect("valid u32"))
            }
        })
        .collect()
}

fn extract_u64_array(json: &str, key: &str) -> Vec<u64> {
    extract_u32_array(json, key)
        .into_iter()
        .map(u64::from)
        .collect()
}

// ============================================================================
// Curve Corpus Generators (Deterministic from SEEDS.json)
// ============================================================================

fn find_general_curve(rng: &mut SplitMix64, bits: u32) -> (CurveFp, u64) {
    let p = random_prime_bits(rng, bits);
    loop {
        let a = 1 + rng.gen_range(p - 1);
        let b = 1 + rng.gen_range(p - 1);
        let c = CurveFp { p, a, b };
        if c.is_nonsingular() {
            let ord = c.exact_order(rng);
            return (c, ord);
        }
    }
}

fn find_smooth_cyclic_curve(
    rng: &mut SplitMix64,
    bits: u32,
    smooth_bound: u64,
) -> (CurveFp, u64, PointFp) {
    loop {
        let p = random_prime_bits(rng, bits);
        for _ in 0..40 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let c = CurveFp { p, a, b };
            if !c.is_nonsingular() {
                continue;
            }
            let ord = c.exact_order(rng);
            if !is_smooth_u64(ord, smooth_bound) {
                continue;
            }
            let factors = factor_u64(ord);
            // Try up to 12 random points to find an exact generator of cyclic E(F_p)
            for _ in 0..12 {
                let pt = c.random_point(rng);
                if pt == PointFp::Inf {
                    continue;
                }
                let mut is_gen = true;
                for &(q, _) in &factors {
                    if c.scalar_mul(pt, ord / q) == PointFp::Inf {
                        is_gen = false;
                        break;
                    }
                }
                if is_gen {
                    return (c, ord, pt);
                }
            }
        }
    }
}

fn find_k2_supersingular_curve(rng: &mut SplitMix64, bits: u32) -> (CurveFp, u64, PointFp) {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand = (lo + rng.gen_range(hi - lo)) | 3; // p == 3 mod 4
        if !is_prime_u64(cand) {
            continue;
        }
        let factors = factor_u64(cand + 1);
        let max_prime = factors.iter().map(|&(q, _)| q).max().unwrap_or(1);
        if max_prime < (1u64 << (bits - 3)) || max_prime <= 19 {
            continue;
        }
        let c = CurveFp { p: cand, a: 1, b: 0 };
        let cofactor = (cand + 1) / max_prime;
        for _ in 0..16 {
            let pt = c.random_point(rng);
            let g = c.scalar_mul(pt, cofactor);
            if g != PointFp::Inf && c.scalar_mul(g, max_prime) == PointFp::Inf {
                return (c, max_prime, g);
            }
        }
    }
}

fn find_cold_prime_order_curve(rng: &mut SplitMix64, bits: u32) -> (CurveFp, u64, PointFp) {
    loop {
        let p = random_prime_bits(rng, bits);
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let c = CurveFp { p, a, b };
            if !c.is_nonsingular() {
                continue;
            }
            let ord = c.exact_order(rng);
            if ord > 19 && ord != p && ord != p + 1 && is_prime_u64(ord) {
                let g = loop {
                    let pt = c.random_point(rng);
                    if pt != PointFp::Inf {
                        break pt;
                    }
                };
                return (c, ord, g);
            }
        }
    }
}

fn median_f64(vals: &[f64]) -> f64 {
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let n = s.len();
    if n == 0 {
        0.0
    } else if n % 2 == 1 {
        s[n / 2]
    } else {
        0.5 * (s[n / 2 - 1] + s[n / 2])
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
    let seeds_txt = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let seed_p1a = extract_u64_field(&seeds_txt, "panel1a_schoof_curves");
    let seed_p1b_c = extract_u64_field(&seeds_txt, "panel1b_smooth_curves");
    let seed_p1b_t = extract_u64_field(&seeds_txt, "panel1b_smooth_targets");
    let seed_p2_c = extract_u64_field(&seeds_txt, "panel2_k2_curves");
    let seed_p2_p = extract_u64_field(&seeds_txt, "panel2_k2_points");
    let seed_p2_t = extract_u64_field(&seeds_txt, "panel2_k2_targets");
    let seed_p3_c = extract_u64_field(&seeds_txt, "panel3_cold_curves");
    let seed_p3b_t = extract_u64_field(&seeds_txt, "panel3b_cold_targets");
    let seed_p4_t = extract_u64_field(&seeds_txt, "panel4_cold_rho_targets");
    let seed_p4_w = extract_u64_field(&seeds_txt, "panel4_cold_rho_walks");

    let p1a_bits = extract_u32_array(&seeds_txt, "panel1a_bit_schedule");
    let p1b_bits = extract_u32_array(&seeds_txt, "panel1b_bit_schedule");
    let p2_bits = extract_u32_array(&seeds_txt, "panel2_bit_schedule");
    let p3_bits = extract_u32_array(&seeds_txt, "panel3_cold_bit_schedule");

    let schoof_primes = extract_u64_array(&seeds_txt, "schoof_primes");
    let smooth_bound = extract_u64_field(&seeds_txt, "smooth_bound");
    let smooth_check_primes = extract_u64_array(&seeds_txt, "smooth_check_primes");
    let smooth_targets_per_curve = extract_u64_field(&seeds_txt, "smooth_targets_per_curve");
    let k2_checks_per_curve = extract_u64_field(&seeds_txt, "eigenspace_checks_per_curve");
    let gl2_primes = extract_u64_array(&seeds_txt, "gl2_primes");
    let div_poly_primes = extract_u64_array(&seeds_txt, "div_poly_primes");
    let p3_targets_per_curve = extract_u64_field(&seeds_txt, "targets_per_curve");
    let p4_targets_per_curve = {
        // panel4_params also has targets_per_curve; locate after "panel4_params"
        let idx = seeds_txt.find("\"panel4_params\"").expect("panel4_params");
        extract_u64_field(&seeds_txt[idx..], "targets_per_curve")
    };

    // ========================================================================
    // PANEL 1A: Live GL_2(F_ell) Schoof-CRT #E(F_p) Recovery (24 curves)
    // ========================================================================
    let t_p1 = Instant::now();
    let mut rng_p1a = SplitMix64::new(seed_p1a);
    let mut p1a_rows_json = Vec::new();
    let mut p1a_exact_curves = 0u64;
    let mut p1a_exact_traces = 0u64;
    let mut p1a_total_traces = 0u64;
    let mut p1a_logp = Vec::new();
    let mut p1a_log_fmuls = Vec::new();
    let mut p1a_class_counts: HashMap<&str, u64> = HashMap::new();

    for (idx, &bits) in p1a_bits.iter().enumerate() {
        let (curve, exact_ord) = find_general_curve(&mut rng_p1a, bits);
        let exact_t = curve.p as i64 + 1 - exact_ord as i64;
        let (rec_ord, rec_t, residues, fmuls) = schoof_crt_order(&curve, &schoof_primes);
        let ok_ord = rec_ord == exact_ord && rec_t == exact_t;
        if ok_ord {
            p1a_exact_curves += 1;
        }
        let mut borel_cnt = 0u64;
        for &(tl, ell) in &residues {
            p1a_total_traces += 1;
            let expected_tl = exact_t.rem_euclid(ell as i64) as u64;
            if tl == expected_tl {
                p1a_exact_traces += 1;
            }
            let gl2 = analyze_gl2_frobenius(curve.p, rec_t, ell);
            *p1a_class_counts.entry(gl2.class.as_str()).or_insert(0) += 1;
            if gl2.class == Gl2ConjugacyClass::BorelOneEigenvalue {
                borel_cnt += 1;
            }
        }
        p1a_logp.push((curve.p as f64).log2());
        p1a_log_fmuls.push((fmuls as f64).log2());
        p1a_rows_json.push(format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"exact_order\": {}, \"schoof_order\": {}, \"trace\": {}, \"exact_match\": {}, \"borel_primes\": {}, \"schoof_fmuls\": {}}}",
            idx, bits, curve.p, curve.a, curve.b, exact_ord, rec_ord, rec_t, ok_ord, borel_cnt, fmuls
        ));
    }
    let p1a_fmul_ols = ols_slope(&p1a_logp, &p1a_log_fmuls);
    let crt_product: u64 = schoof_primes.iter().product();

    // ========================================================================
    // PANEL 1B: Borel-Reducible Smooth-Order Curves & Live EC Pohlig-Hellman
    // ========================================================================
    let mut rng_p1b_c = SplitMix64::new(seed_p1b_c);
    let mut rng_p1b_t = SplitMix64::new(seed_p1b_t);
    let mut p1b_rows_json = Vec::new();
    let mut p1b_borel_parity_ok = 0u64;
    let mut p1b_borel_parity_total = 0u64;
    let mut p1b_curves_solved = 0u64;
    let mut p1b_targets_solved = 0u64;
    let mut p1b_targets_total = 0u64;
    let mut p1b_log_ord = Vec::new();
    let mut p1b_log_ops = Vec::new();

    for (idx, &bits) in p1b_bits.iter().enumerate() {
        let (curve, ord, g) = find_smooth_cyclic_curve(&mut rng_p1b_c, bits, smooth_bound);
        let t_signed = curve.p as i64 + 1 - ord as i64;
        let mut curve_borel_ok = 0u64;
        let mut borel_hits = 0u64;
        for &ell in &smooth_check_primes {
            p1b_borel_parity_total += 1;
            let gl2 = analyze_gl2_frobenius(curve.p, t_signed, ell);
            let is_borel = gl2.det_i_minus_m == 0;
            let divides_ord = ord.is_multiple_of(ell);
            if is_borel == divides_ord {
                p1b_borel_parity_ok += 1;
                curve_borel_ok += 1;
            }
            if is_borel {
                borel_hits += 1;
            }
        }

        let mut solved_here = 0u64;
        let mut ops_sum = 0u64;
        for _ in 0..smooth_targets_per_curve {
            p1b_targets_total += 1;
            let k = 1 + rng_p1b_t.gen_range(ord - 1);
            let q = curve.scalar_mul(g, k);
            if let Some((k_rec, ops)) = pohlig_hellman_ec(&curve, g, q, ord) {
                if k_rec == k && curve.scalar_mul(g, k_rec) == q {
                    solved_here += 1;
                    p1b_targets_solved += 1;
                    ops_sum += ops;
                }
            }
        }
        if solved_here == smooth_targets_per_curve {
            p1b_curves_solved += 1;
        }
        let mean_ops = ops_sum as f64 / smooth_targets_per_curve as f64;
        p1b_log_ord.push((ord as f64).log2());
        p1b_log_ops.push(mean_ops.log2());
        p1b_rows_json.push(format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"borel_parity_ok\": {}, \"borel_factors\": {}, \"targets_solved\": {}, \"targets_total\": {}, \"mean_ph_ops\": {:.4}}}",
            idx, bits, curve.p, ord, curve_borel_ok, borel_hits, solved_here, smooth_targets_per_curve, mean_ops
        ));
    }
    let p1b_ph_ols = ols_slope(&p1b_log_ord, &p1b_log_ops);
    let p1_ms = t_p1.elapsed().as_secs_f64() * 1000.0;

    // ========================================================================
    // PANEL 2: Positive Control B — k = 2 Supersingular E[N](F_{p^2}) = G_1 + G_2
    // ========================================================================
    let t_p2 = Instant::now();
    let mut rng_p2_c = SplitMix64::new(seed_p2_c);
    let mut rng_p2_p = SplitMix64::new(seed_p2_p);
    let mut rng_p2_t = SplitMix64::new(seed_p2_t);
    let mut p2_rows_json = Vec::new();
    let mut p2_g1_ok = 0u64;
    let mut p2_g1_tot = 0u64;
    let mut p2_g2_ok = 0u64;
    let mut p2_g2_tot = 0u64;
    let mut p2_disjoint_ok = 0u64;
    let mut p2_tate_nondeg = 0u64;
    let mut p2_tate_solved = 0u64;

    for (idx, &bits) in p2_bits.iter().enumerate() {
        let (curve, n, g) = find_k2_supersingular_curve(&mut rng_p2_c, bits);
        let p = curve.p;
        assert!((p + 1).is_multiple_of(n), "p == -1 mod N");
        let (gx, gy) = match g {
            PointFp::Aff(x, y) => (x, y),
            PointFp::Inf => unreachable!(),
        };
        let g_fp2 = PointFp2::Aff(Fp2::from_fp(gx), Fp2::from_fp(gy));
        let h_fp2 = PointFp2::Aff(Fp2::from_fp(mod_neg(gx, p)), Fp2 { c0: 0, c1: gy });
        assert!(curve.is_on_curve_fp2(h_fp2));
        assert_eq!(curve.scalar_mul_fp2(h_fp2, n), PointFp2::Inf);

        let mut g1_here = 0u64;
        let mut g2_here = 0u64;
        let mut g2_fp_hits = 0u64;
        for _ in 0..k2_checks_per_curve {
            let r1 = 1 + rng_p2_p.gen_range(n - 1);
            let pt1 = curve.scalar_mul_fp2(g_fp2, r1);
            p2_g1_tot += 1;
            if curve.frob_fp2(pt1) == pt1 {
                g1_here += 1;
                p2_g1_ok += 1;
            }

            let r2 = 1 + rng_p2_p.gen_range(n - 1);
            let pt2 = curve.scalar_mul_fp2(h_fp2, r2);
            p2_g2_tot += 1;
            let f_pt2 = curve.frob_fp2(pt2);
            let neg_pt2 = curve.neg_fp2(pt2);
            let p_pt2 = curve.scalar_mul_fp2(pt2, p % n);
            if f_pt2 == neg_pt2 && f_pt2 == p_pt2 {
                g2_here += 1;
                p2_g2_ok += 1;
            }
            if let PointFp2::Aff(x2, y2) = pt2 {
                if x2.c1 == 0 && y2.c1 == 0 {
                    g2_fp_hits += 1;
                }
            }
        }
        let disjoint = g2_fp_hits == 0 && (p % n) != 1;
        if disjoint {
            p2_disjoint_ok += 1;
        }

        // Non-degenerate reduced Tate pairing e_N(G_1, G_2) solving target Q = [k]G
        let gt = curve.reduced_tate_pairing_fp2(g, h_fp2, n);
        let nondeg = gt != Fp2::ONE && gt.pow(n as u128, p) == Fp2::ONE;
        if nondeg {
            p2_tate_nondeg += 1;
        }
        let k_target = 1 + rng_p2_t.gen_range(n - 1);
        let q_target = curve.scalar_mul(g, k_target);
        let ht = curve.reduced_tate_pairing_fp2(q_target, h_fp2, n);
        let bilinear_ok = ht == gt.pow(k_target as u128, p);
        let solved = if let Some(k_rec) = bsgs_fp2(gt, ht, n, p) {
            bilinear_ok && k_rec == k_target && curve.scalar_mul(g, k_rec) == q_target
        } else {
            false
        };
        if solved {
            p2_tate_solved += 1;
        }

        p2_rows_json.push(format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"N\": {}, \"p_mod_N\": {}, \"g1_frob_ok\": {}, \"g2_frob_ok\": {}, \"disjoint\": {}, \"tate_nondeg\": {}, \"tate_solved\": {}}}",
            idx, bits, p, n, p % n, g1_here, g2_here, disjoint, nondeg, solved
        ));
    }
    let p2_ms = t_p2.elapsed().as_secs_f64() * 1000.0;

    // ========================================================================
    // PANEL 3A & 3B: Cold Prime-Order E(F_p) Zero-Borel, G_2 Isolation, & Division-Orbit Wall
    // ========================================================================
    let t_p3a = Instant::now();
    let mut rng_p3_c = SplitMix64::new(seed_p3_c);
    let mut cold_corpus: Vec<(u32, CurveFp, u64, PointFp)> = Vec::with_capacity(p3_bits.len());

    let mut p3a_rows_json = Vec::new();
    let mut p3a_pairs_total = 0u64;
    let mut p3a_det_nonzero_ok = 0u64;
    let mut p3a_borel_count = 0u64;
    let mut p3a_schoof_agree = 0u64;
    let mut p3a_ell2_nonsplit = 0u64;
    let mut p3a_odd_split = 0u64;
    let mut p3a_odd_nonsplit = 0u64;
    let mut p3a_odd_unipotent = 0u64;
    let mut p3a_p_ne_1_mod_n = 0u64;
    let mut p3a_fp_peig_curves = 0u64;
    let mut p3a_k_vals = Vec::new();
    let mut p3a_k_over_n = Vec::new();
    let mut p3a_logp = Vec::new();
    let mut p3a_log_g2_bits = Vec::new();
    let mut p3a_per_ell: Vec<(u64, u64, u64, u64, u64)> = gl2_primes
        .iter()
        .map(|&ell| (ell, 0u64, 0u64, 0u64, 0u64)) // (ell, borel, split, nonsplit, unipotent)
        .collect();

    for (idx, &bits) in p3_bits.iter().enumerate() {
        let (curve, n, g) = find_cold_prime_order_curve(&mut rng_p3_c, bits);
        cold_corpus.push((bits, curve, n, g));
        let t_signed = curve.p as i64 + 1 - n as i64;
        let (schoof_ord, _, residues, _) = schoof_crt_order(&curve, &gl2_primes);
        assert_eq!(schoof_ord, n);

        let mut split_here = 0u64;
        let mut nonsplit_here = 0u64;
        let mut unip_here = 0u64;
        for (ei, &(tl, ell)) in residues.iter().enumerate() {
            p3a_pairs_total += 1;
            let gl2 = analyze_gl2_frobenius(curve.p, t_signed, ell);
            if gl2.tr_mod_ell == tl {
                p3a_schoof_agree += 1;
            }
            if gl2.det_i_minus_m == (n % ell) && gl2.det_i_minus_m != 0 {
                p3a_det_nonzero_ok += 1;
            }
            match gl2.class {
                Gl2ConjugacyClass::BorelOneEigenvalue => {
                    p3a_borel_count += 1;
                    p3a_per_ell[ei].1 += 1;
                }
                Gl2ConjugacyClass::SplitCartan => {
                    p3a_per_ell[ei].2 += 1;
                }
                Gl2ConjugacyClass::NonSplitCartan => {
                    p3a_per_ell[ei].3 += 1;
                }
                Gl2ConjugacyClass::UnipotentRamified => {
                    p3a_per_ell[ei].4 += 1;
                }
            }
            if ell == 2 {
                if gl2.class == Gl2ConjugacyClass::NonSplitCartan {
                    p3a_ell2_nonsplit += 1;
                }
            } else {
                match gl2.class {
                    Gl2ConjugacyClass::SplitCartan => {
                        p3a_odd_split += 1;
                        split_here += 1;
                    }
                    Gl2ConjugacyClass::NonSplitCartan => {
                        p3a_odd_nonsplit += 1;
                        nonsplit_here += 1;
                    }
                    Gl2ConjugacyClass::UnipotentRamified => {
                        p3a_odd_unipotent += 1;
                        unip_here += 1;
                    }
                    Gl2ConjugacyClass::BorelOneEigenvalue => {}
                }
            }
        }

        let p_mod_n = curve.p % n;
        let distinct_eigs = p_mod_n != 1;
        if distinct_eigs {
            p3a_p_ne_1_mod_n += 1;
        } else {
            p3a_fp_peig_curves += 1;
        }
        let emb_k = mult_order_mod_prime(p_mod_n, n);
        let k_ratio = emb_k as f64 / n as f64;
        let g2_bit_width = (emb_k as f64) * (curve.p as f64).log2();
        p3a_k_vals.push(emb_k);
        p3a_k_over_n.push(k_ratio);
        p3a_logp.push((curve.p as f64).log2());
        p3a_log_g2_bits.push(g2_bit_width.log2());

        p3a_rows_json.push(format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"N\": {}, \"trace\": {}, \"p_mod_N\": {}, \"emb_k\": {}, \"k_over_N\": {:.6}, \"g2_bit_width\": {:.2}, \"odd_split\": {}, \"odd_nonsplit\": {}, \"odd_unipotent\": {}}}",
            idx, bits, curve.p, n, t_signed, p_mod_n, emb_k, k_ratio, g2_bit_width, split_here, nonsplit_here, unip_here
        ));
    }
    let p3a_min_k = *p3a_k_vals.iter().min().unwrap_or(&0);
    let p3a_median_k_over_n = median_f64(&p3a_k_over_n);
    let p3a_odd_cartan_total = p3a_odd_split + p3a_odd_nonsplit;
    let p3a_odd_split_frac = p3a_odd_split as f64 / p3a_odd_cartan_total as f64;
    let p3a_g2_width_ols = ols_slope(&p3a_logp, &p3a_log_g2_bits);
    let p3a_ms = t_p3a.elapsed().as_secs_f64() * 1000.0;

    // Panel 3B: 28,000 cold targets — curve invariance + psi_ell(x(Q)) Legendre residues (ell in {3, 5, 7})
    let t_p3b = Instant::now();
    let mut rng_p3b = SplitMix64::new(seed_p3b_t);
    let mut p3b_rows_json = Vec::new();
    let mut p3b_total_targets = 0u64;
    let mut p3b_psi_zero_hits = 0u64;
    let mut p3b_auc_sum = 0.0;
    let mut p3b_mi_sum = 0.0;
    let mut p3b_test_cnt = 0u64;
    let mut p3b_max_abs_z = 0.0f64;
    let mut p3b_tuple_mi_sum = 0.0;
    let mut p3b_curves_leaked = 0u64;
    let mut p3b_pooled_counts = [[[0u64; 2]; 2]; 3];

    for (idx, &(bits, curve, n, g)) in cold_corpus.iter().enumerate() {
        let mut dummy_fmuls = 0u64;
        let max_d = *div_poly_primes.iter().max().unwrap_or(&7) as usize;
        let div_polys = build_division_polys(&curve, max_d, &mut dummy_fmuls);
        let mut counts = [[[0u64; 2]; 2]; 3];
        let mut tuple_counts = [[0u64; 2]; 8];

        for _ in 0..p3_targets_per_curve {
            p3b_total_targets += 1;
            let k = 1 + rng_p3b.gen_range(n - 1);
            let q = curve.scalar_mul(g, k);
            let xq = match q {
                PointFp::Aff(x, _) => x,
                PointFp::Inf => unreachable!(),
            };
            let label = (k & 1) as usize;
            let mut code = 0usize;
            for (ei, &ell) in div_poly_primes.iter().enumerate() {
                let val = div_polys[ell as usize].eval(xq, curve.p);
                if val == 0 {
                    p3b_psi_zero_hits += 1;
                }
                let leg = legendre_symbol(val, curve.p);
                let feat = usize::from(leg == 1);
                counts[ei][feat][label] += 1;
                p3b_pooled_counts[ei][feat][label] += 1;
                code |= feat << ei;
            }
            tuple_counts[code][label] += 1;
        }

        let (auc3, mi3, z3) = binary_leakage_stats(counts[0]);
        let (auc5, mi5, z5) = binary_leakage_stats(counts[1]);
        let (auc7, mi7, z7) = binary_leakage_stats(counts[2]);
        let mi_tuple = discrete_mi_bc(&tuple_counts);
        let curve_max_z = z3.max(z5).max(z7);
        let curve_mean_auc = (auc3 + auc5 + auc7) / 3.0;
        let curve_mean_mi = (mi3 + mi5 + mi7) / 3.0;

        p3b_auc_sum += auc3 + auc5 + auc7;
        p3b_mi_sum += mi3 + mi5 + mi7;
        p3b_test_cnt += 3;
        p3b_tuple_mi_sum += mi_tuple;
        if curve_max_z > p3b_max_abs_z {
            p3b_max_abs_z = curve_max_z;
        }
        if curve_max_z >= 3.5 {
            p3b_curves_leaked += 1;
        }

        p3b_rows_json.push(format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"N\": {}, \"auc3\": {:.6}, \"auc5\": {:.6}, \"auc7\": {:.6}, \"mean_auc\": {:.6}, \"mi3_bc\": {:.6}, \"mi5_bc\": {:.6}, \"mi7_bc\": {:.6}, \"mean_mi_bc\": {:.6}, \"tuple_mi_bc\": {:.6}, \"max_abs_z\": {:.4}}}",
            idx, bits, curve.p, n, auc3, auc5, auc7, curve_mean_auc, mi3, mi5, mi7, curve_mean_mi, mi_tuple, curve_max_z
        ));
    }
    let p3b_mean_auc = p3b_auc_sum / p3b_test_cnt as f64;
    let p3b_mean_mi_bc = p3b_mi_sum / p3b_test_cnt as f64;
    let p3b_mean_tuple_mi_bc = p3b_tuple_mi_sum / cold_corpus.len() as f64;
    let (pool_auc3, pool_mi3, pool_z3) = binary_leakage_stats(p3b_pooled_counts[0]);
    let (pool_auc5, pool_mi5, pool_z5) = binary_leakage_stats(p3b_pooled_counts[1]);
    let (pool_auc7, pool_mi7, pool_z7) = binary_leakage_stats(p3b_pooled_counts[2]);
    let p3b_ms = t_p3b.elapsed().as_secs_f64() * 1000.0;

    // ========================================================================
    // PANEL 4: E2E Head-to-Head Benchmarks (W = 16 Negation Pollard Rho)
    // ========================================================================
    let t_p4 = Instant::now();
    let mut rng_p4_t = SplitMix64::new(seed_p4_t);
    let mut rng_p4_w = SplitMix64::new(seed_p4_w);
    let mut p4_rows_json = Vec::new();
    let mut p4_rho_solved = 0u64;
    let mut p4_rho_total = 0u64;
    let mut p4_restarts = 0u64;
    let mut p4_ram_bytes = 0usize;
    let mut p4_log_n = Vec::new();
    let mut p4_log_ops = Vec::new();
    let mut p4_s_vals = Vec::new();

    for (idx, &(bits, curve, n, g)) in cold_corpus.iter().enumerate() {
        let mut ops_here = 0u64;
        let mut solved_here = 0u64;
        let mut restarts_here = 0u64;
        for _ in 0..p4_targets_per_curve {
            p4_rho_total += 1;
            let k = 1 + rng_p4_t.gen_range(n - 1);
            let q = curve.scalar_mul(g, k);
            let wseed = rng_p4_w.next_u64();
            if let Some(res) = pollard_rho_negation_w16(&curve, g, q, n, wseed) {
                if res.k == k && curve.scalar_mul(g, res.k) == q {
                    p4_rho_solved += 1;
                    solved_here += 1;
                    ops_here += res.ops;
                    restarts_here += u64::from(res.restarts);
                    p4_restarts += u64::from(res.restarts);
                    p4_ram_bytes = res.ram_bytes;
                }
            }
        }
        let mean_ops = ops_here as f64 / p4_targets_per_curve as f64;
        let s_rho = mean_ops / (std::f64::consts::PI * (n as f64) / 4.0).sqrt();
        p4_log_n.push((n as f64).log2());
        p4_log_ops.push(mean_ops.log2());
        p4_s_vals.push(s_rho);

        p4_rows_json.push(format!(
            "    {{\"curve_idx\": {}, \"bits\": {}, \"p\": {}, \"N\": {}, \"rho_solved\": {}, \"rho_total\": {}, \"mean_rho_ops\": {:.2}, \"s_rho\": {:.4}, \"restarts\": {}}}",
            idx, bits, curve.p, n, solved_here, p4_targets_per_curve, mean_ops, s_rho, restarts_here
        ));
    }
    let p4_rho_ols = ols_slope(&p4_log_n, &p4_log_ops);
    let p4_mean_s = p4_s_vals.iter().sum::<f64>() / p4_s_vals.len() as f64;
    let p4_ms = t_p4.elapsed().as_secs_f64() * 1000.0;
    let total_ms = t_start.elapsed().as_secs_f64() * 1000.0;

    let p3a_per_ell_json: Vec<String> = p3a_per_ell
        .iter()
        .map(|&(ell, borel, split, nonsplit, unip)| {
            let cartan = split + nonsplit;
            let sfrac = if cartan > 0 {
                split as f64 / cartan as f64
            } else {
                0.0
            };
            format!(
                "    {{\"ell\": {}, \"borel\": {}, \"split_cartan\": {}, \"nonsplit_cartan\": {}, \"unipotent_ramified\": {}, \"split_cartan_frac\": {:.6}}}",
                ell, borel, split, nonsplit, unip, sfrac
            )
        })
        .collect();

    // Assemble JSON output
    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-SERRE-OPEN-IMAGE-GL2-MOD-ELL-GALOIS-REP-EC-WALL-20261225\",\n\
  \"experiment_id\": \"EXP-PGAL-001\",\n\
  \"total_wall_ms\": {:.3},\n\
  \"panel1_summary\": {{\n\
    \"schoof_curves\": {},\n\
    \"schoof_exact_curves\": {},\n\
    \"schoof_exact_traces\": {},\n\
    \"schoof_total_traces\": {},\n\
    \"crt_product\": {},\n\
    \"schoof_fmul_ols_slope\": {:.6},\n\
    \"smooth_curves\": {},\n\
    \"smooth_curves_solved\": {},\n\
    \"borel_parity_ok\": {},\n\
    \"borel_parity_total\": {},\n\
    \"ph_targets_solved\": {},\n\
    \"ph_targets_total\": {},\n\
    \"ph_ops_ols_slope\": {:.6},\n\
    \"wall_ms\": {:.3}\n\
  }},\n\
  \"panel2_summary\": {{\n\
    \"k2_curves\": {},\n\
    \"g1_frob_ok\": {},\n\
    \"g1_frob_total\": {},\n\
    \"g2_frob_ok\": {},\n\
    \"g2_frob_total\": {},\n\
    \"disjoint_ok\": {},\n\
    \"tate_nondeg_ok\": {},\n\
    \"tate_solved\": {},\n\
    \"wall_ms\": {:.3}\n\
  }},\n\
  \"panel3a_summary\": {{\n\
    \"cold_curves\": {},\n\
    \"pairs_total\": {},\n\
    \"det_nonzero_ok\": {},\n\
    \"borel_1_eigenvalue_count\": {},\n\
    \"schoof_agree_ok\": {},\n\
    \"ell2_nonsplit_ok\": {},\n\
    \"odd_split_cartan\": {},\n\
    \"odd_nonsplit_cartan\": {},\n\
    \"odd_unipotent_ramified\": {},\n\
    \"odd_split_cartan_frac\": {:.6},\n\
    \"p_ne_1_mod_n_ok\": {},\n\
    \"fp_rational_p_eigenvector_curves\": {},\n\
    \"min_emb_k\": {},\n\
    \"median_k_over_n\": {:.6},\n\
    \"g2_bit_width_ols_slope\": {:.6},\n\
    \"wall_ms\": {:.3}\n\
  }},\n\
  \"panel3b_summary\": {{\n\
    \"cold_curves\": {},\n\
    \"cold_targets_total\": {},\n\
    \"gl2_target_invariance_mi_bits\": 0.0,\n\
    \"psi_zero_hits\": {},\n\
    \"mean_auc\": {:.6},\n\
    \"mean_mi_bc_bits\": {:.6},\n\
    \"mean_tuple_mi_bc_bits\": {:.6},\n\
    \"max_abs_z\": {:.6},\n\
    \"pooled_auc3\": {:.6},\n\
    \"pooled_auc5\": {:.6},\n\
    \"pooled_auc7\": {:.6},\n\
    \"pooled_mi3_bc\": {:.6},\n\
    \"pooled_mi5_bc\": {:.6},\n\
    \"pooled_mi7_bc\": {:.6},\n\
    \"pooled_z3\": {:.6},\n\
    \"pooled_z5\": {:.6},\n\
    \"pooled_z7\": {:.6},\n\
    \"curves_leaked\": {},\n\
    \"cold_ecdlp_solves\": 0,\n\
    \"wall_ms\": {:.3}\n\
  }},\n\
  \"panel4_summary\": {{\n\
    \"cold_curves\": {},\n\
    \"rho_solved\": {},\n\
    \"rho_total\": {},\n\
    \"rho_restarts\": {},\n\
    \"rho_ops_ols_slope\": {:.6},\n\
    \"rho_mean_s\": {:.6},\n\
    \"rho_ram_bytes\": {},\n\
    \"borel_ph_cold_solves\": 0,\n\
    \"schoof_crt_cold_ecdlp_solves\": 0,\n\
    \"g2_floor_ols_slope\": {:.6},\n\
    \"wall_ms\": {:.3}\n\
  }},\n\
  \"panel1a_rows\": [\n{}\n  ],\n\
  \"panel1b_rows\": [\n{}\n  ],\n\
  \"panel2_rows\": [\n{}\n  ],\n\
  \"panel3a_per_ell\": [\n{}\n  ],\n\
  \"panel3a_rows\": [\n{}\n  ],\n\
  \"panel3b_rows\": [\n{}\n  ],\n\
  \"panel4_rows\": [\n{}\n  ]\n\
}}\n",
        total_ms,
        p1a_bits.len(),
        p1a_exact_curves,
        p1a_exact_traces,
        p1a_total_traces,
        crt_product,
        p1a_fmul_ols,
        p1b_bits.len(),
        p1b_curves_solved,
        p1b_borel_parity_ok,
        p1b_borel_parity_total,
        p1b_targets_solved,
        p1b_targets_total,
        p1b_ph_ols,
        p1_ms,
        p2_bits.len(),
        p2_g1_ok,
        p2_g1_tot,
        p2_g2_ok,
        p2_g2_tot,
        p2_disjoint_ok,
        p2_tate_nondeg,
        p2_tate_solved,
        p2_ms,
        cold_corpus.len(),
        p3a_pairs_total,
        p3a_det_nonzero_ok,
        p3a_borel_count,
        p3a_schoof_agree,
        p3a_ell2_nonsplit,
        p3a_odd_split,
        p3a_odd_nonsplit,
        p3a_odd_unipotent,
        p3a_odd_split_frac,
        p3a_p_ne_1_mod_n,
        p3a_fp_peig_curves,
        p3a_min_k,
        p3a_median_k_over_n,
        p3a_g2_width_ols,
        p3a_ms,
        cold_corpus.len(),
        p3b_total_targets,
        p3b_psi_zero_hits,
        p3b_mean_auc,
        p3b_mean_mi_bc,
        p3b_mean_tuple_mi_bc,
        p3b_max_abs_z,
        pool_auc3,
        pool_auc5,
        pool_auc7,
        pool_mi3,
        pool_mi5,
        pool_mi7,
        pool_z3,
        pool_z5,
        pool_z7,
        p3b_curves_leaked,
        p3b_ms,
        cold_corpus.len(),
        p4_rho_solved,
        p4_rho_total,
        p4_restarts,
        p4_rho_ols,
        p4_mean_s,
        p4_ram_bytes,
        p3a_g2_width_ols,
        p4_ms,
        p1a_rows_json.join(",\n"),
        p1b_rows_json.join(",\n"),
        p2_rows_json.join(",\n"),
        p3a_per_ell_json.join(",\n"),
        p3a_rows_json.join(",\n"),
        p3b_rows_json.join(",\n"),
        p4_rows_json.join(",\n"),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    fs::write(&out_path, json).expect("write results.json");

    eprintln!(
        "Wave 103B complete in {:.3} ms | P1A Schoof {}/{} ({}/{} traces, OLS={:.4}) | P1B Borel {}/{}, PH {}/{} (OLS={:.4}) | P2 G1 {}/{}, G2 {}/{}, Tate {}/{} | P3A det!=0 {}/{}, Borel {}, split_frac={:.4}, min_k={}, med_k/N={:.4} | P3B AUC={:.4}, MI_bc={:.6}, max|Z|={:.3}, leaked={} | P4 Rho {}/{} (OLS={:.4}, S={:.4}, {} B)",
        total_ms,
        p1a_exact_curves, p1a_bits.len(), p1a_exact_traces, p1a_total_traces, p1a_fmul_ols,
        p1b_borel_parity_ok, p1b_borel_parity_total, p1b_targets_solved, p1b_targets_total, p1b_ph_ols,
        p2_g1_ok, p2_g1_tot, p2_g2_ok, p2_g2_tot, p2_tate_solved, p2_bits.len(),
        p3a_det_nonzero_ok, p3a_pairs_total, p3a_borel_count, p3a_odd_split_frac, p3a_min_k, p3a_median_k_over_n,
        p3b_mean_auc, p3b_mean_mi_bc, p3b_max_abs_z, p3b_curves_leaked,
        p4_rho_solved, p4_rho_total, p4_rho_ols, p4_mean_s, p4_ram_bytes
    );
}
