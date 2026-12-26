#![forbid(unsafe_code)]
//! CLI runner for Wave 105C (EXP-PKOB-001): executes Panels 1-4 from SEEDS.json
//! and emits structured JSON results for benchrec, Otto verification, and REPORT.{md,svg,pdf}.

use prime_koblitz_tau_orbit::{
    fp_pollard_rho, koblitz_pollard_rho, ols_fit, sample_cold_fp_curve, welch_z, BinOps, Fp3Field,
    FpOps, FpPoint, KoblitzCurve, OlsFit, QuotientMode, SplitMix64,
};
use std::collections::BTreeSet;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + needle.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().expect("invalid u64")
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}}",
        o.n, o.slope, o.intercept, o.r2, o.se_slope, o.ci95_lo, o.ci95_hi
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
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");

    let s_p1_targets = parse_u64_field(&seeds_text, "panel1_koblitz_targets");
    let s_p1_walks = parse_u64_field(&seeds_text, "panel1_koblitz_walks");
    let s_p1_orbits = parse_u64_field(&seeds_text, "panel1_koblitz_orbits");
    let s_p2_tnaf = parse_u64_field(&seeds_text, "panel2_tnaf_scalars");
    let s_p3a_curves = parse_u64_field(&seeds_text, "panel3a_fp_curve_gen");
    let s_p3a_pts = parse_u64_field(&seeds_text, "panel3a_fp_points");
    let s_p3a_fp3 = parse_u64_field(&seeds_text, "panel3a_fp3_lift");
    let s_p3b_targets = parse_u64_field(&seeds_text, "panel3b_fp_rho_targets");
    let s_p3b_walks = parse_u64_field(&seeds_text, "panel3b_fp_rho_walks");

    let p1_targets_per_curve = parse_u64_field(&seeds_text, "targets_per_curve") as usize;
    let p1_orbit_pts = parse_u64_field(&seeds_text, "orbit_audit_points_per_curve") as usize;
    let p1_walk_w = parse_u64_field(&seeds_text, "rho_walk_width") as usize;
    let p2_tnaf_per_curve = parse_u64_field(&seeds_text, "tnaf_scalars_per_curve") as usize;
    let p3_cold_pts = parse_u64_field(&seeds_text, "cold_points_per_curve") as usize;
    let p3_fp3_curves = parse_u64_field(&seeds_text, "fp3_lift_curves") as usize;
    let p3_fp3_pts = parse_u64_field(&seeds_text, "fp3_points_per_curve") as usize;
    let p3_rho_targets = parse_u64_field(&seeds_text, "rho_targets_per_curve") as usize;

    // ========================================================================
    // PANEL 1: Positive Control A - Binary Koblitz E_a(F_{2^m}) <-1, tau> Rho
    // ========================================================================
    let koblitz_specs = [
        (11u32, 1u32, 0x805u32, 2u64, 991u64),
        (13u32, 0u32, 0x201bu32, 4u64, 2003u64),
        (17u32, 1u32, 0x20009u32, 2u64, 65587u64),
        (19u32, 1u32, 0x80027u32, 2u64, 262543u64),
    ];

    let mut rng_p1_tgt = SplitMix64::new(s_p1_targets);
    let mut rng_p1_wlk = SplitMix64::new(s_p1_walks);
    let mut rng_p1_orb = SplitMix64::new(s_p1_orbits);

    let mut koblitz_curves = Vec::new();
    let mut p1_rows_json = Vec::new();
    let mut p1_total_orb_pts = 0usize;
    let mut p1_verified_eigen = 0usize;
    let mut p1_verified_char_eq = 0usize;
    let mut p1_verified_orb_2m = 0usize;
    let mut p1_total_targets = 0usize;
    let mut p1_plain_verified = 0usize;
    let mut p1_neg_verified = 0usize;
    let mut p1_frob_verified = 0usize;
    let mut p1_max_peak_bytes = 0usize;

    let mut p1_log_n = Vec::new();
    let mut p1_log_plain = Vec::new();
    let mut p1_log_neg = Vec::new();
    let mut p1_log_frob = Vec::new();

    let mut m17_plain_over_frob = 0.0f64;
    let mut m19_plain_over_frob = 0.0f64;
    let mut m17_neg_over_frob = 0.0f64;
    let mut m19_neg_over_frob = 0.0f64;

    for &(m, a, poly, cof, order) in &koblitz_specs {
        let curve = KoblitzCurve::from_spec(m, a, poly, cof, order);
        let mut ops_chk = BinOps::default();
        let mut eigen_ok = 0usize;
        let mut char_ok = 0usize;
        let mut orb_ok = 0usize;
        for _ in 0..p1_orbit_pts {
            let k = 1 + rng_p1_orb.gen_range(order - 1);
            let p = curve.mul_binary(curve.gen, k).0;
            let tau_p = curve.tau(p);
            if curve.mul_binary(p, curve.lambda_tau).0 == tau_p {
                eigen_ok += 1;
            }
            let tau2_p = curve.tau(tau_p);
            let two_p = curve.double_counted(p, &mut ops_chk);
            let mu_tau = if curve.mu == 1 { curve.neg(tau_p) } else { tau_p };
            let sum = curve.add_counted(curve.add_counted(tau2_p, mu_tau, &mut ops_chk), two_p, &mut ops_chk);
            if sum == prime_koblitz_tau_orbit::BinPoint::Inf {
                char_ok += 1;
            }
            if curve.orbit_size_frob_neg(p) == (2 * m) as usize {
                orb_ok += 1;
            }
        }
        p1_total_orb_pts += p1_orbit_pts;
        p1_verified_eigen += eigen_ok;
        p1_verified_char_eq += char_ok;
        p1_verified_orb_2m += orb_ok;

        let mut plain_steps = Vec::with_capacity(p1_targets_per_curve);
        let mut neg_steps = Vec::with_capacity(p1_targets_per_curve);
        let mut frob_steps = Vec::with_capacity(p1_targets_per_curve);
        let mut plain_ms = 0.0f64;
        let mut neg_ms = 0.0f64;
        let mut frob_ms = 0.0f64;

        for _ in 0..p1_targets_per_curve {
            let k_sec = 2 + rng_p1_tgt.gen_range(order - 3);
            let q = curve.mul_binary(curve.gen, k_sec).0;
            let w_seed = rng_p1_wlk.next_u64();

            let rp = koblitz_pollard_rho(&curve, q, QuotientMode::Plain, p1_walk_w, w_seed);
            let rn = koblitz_pollard_rho(&curve, q, QuotientMode::Neg, p1_walk_w, w_seed);
            let rf = koblitz_pollard_rho(&curve, q, QuotientMode::FrobNeg, p1_walk_w, w_seed);

            assert!(rp.verified && rp.k_rec == k_sec);
            assert!(rn.verified && rn.k_rec == k_sec);
            assert!(rf.verified && rf.k_rec == k_sec);

            p1_total_targets += 1;
            p1_plain_verified += 1;
            p1_neg_verified += 1;
            p1_frob_verified += 1;
            p1_max_peak_bytes = p1_max_peak_bytes.max(rp.peak_bytes).max(rn.peak_bytes).max(rf.peak_bytes);

            plain_steps.push(rp.steps as f64);
            neg_steps.push(rn.steps as f64);
            frob_steps.push(rf.steps as f64);
            plain_ms += rp.wall_ms;
            neg_ms += rn.wall_ms;
            frob_ms += rf.wall_ms;
        }

        let mean_plain = plain_steps.iter().sum::<f64>() / (p1_targets_per_curve as f64);
        let mean_neg = neg_steps.iter().sum::<f64>() / (p1_targets_per_curve as f64);
        let mean_frob = frob_steps.iter().sum::<f64>() / (p1_targets_per_curve as f64);
        let speedup_vs_neg = mean_neg / mean_frob;
        let speedup_vs_plain = mean_plain / mean_frob;
        let neg_vs_plain = mean_plain / mean_neg;
        let theory_sqrt_m = (m as f64).sqrt();
        let theory_sqrt_2m = ((2 * m) as f64).sqrt();

        if m == 17 {
            m17_plain_over_frob = speedup_vs_plain;
            m17_neg_over_frob = speedup_vs_neg;
        }
        if m == 19 {
            m19_plain_over_frob = speedup_vs_plain;
            m19_neg_over_frob = speedup_vs_neg;
        }

        p1_log_n.push((order as f64).log2());
        p1_log_plain.push(mean_plain.log2());
        p1_log_neg.push(mean_neg.log2());
        p1_log_frob.push(mean_frob.log2());

        p1_rows_json.push(format!(
            concat!(
                "{{\"m\":{},\"a\":{},\"mu\":{},\"poly_hex\":\"0x{:x}\",\"cofactor\":{},\"order\":{},\"order_bits\":{},",
                "\"lambda_tau\":{},\"orbit_size_expected\":{},\"eigen_verified\":{},\"char_eq_verified\":{},\"orbit_2m_verified\":{},",
                "\"targets\":{},\"mean_plain_steps\":{:.3},\"mean_neg_steps\":{:.3},\"mean_frob_neg_steps\":{:.3},",
                "\"speedup_neg_over_plain\":{:.4},\"speedup_frob_over_neg\":{:.4},\"speedup_frob_over_plain\":{:.4},",
                "\"theory_sqrt_m\":{:.4},\"theory_sqrt_2m\":{:.4},\"bits_saved_frob_over_plain\":{:.4},",
                "\"mean_plain_ms\":{:.4},\"mean_neg_ms\":{:.4},\"mean_frob_neg_ms\":{:.4}}}"
            ),
            m, a, curve.mu, poly, cof, order, 64 - order.leading_zeros(),
            curve.lambda_tau, 2 * m, eigen_ok, char_ok, orb_ok,
            p1_targets_per_curve, mean_plain, mean_neg, mean_frob,
            neg_vs_plain, speedup_vs_neg, speedup_vs_plain,
            theory_sqrt_m, theory_sqrt_2m, speedup_vs_plain.log2(),
            plain_ms / (p1_targets_per_curve as f64),
            neg_ms / (p1_targets_per_curve as f64),
            frob_ms / (p1_targets_per_curve as f64),
        ));

        koblitz_curves.push(curve);
    }

    let p1_ols_plain = ols_fit(&p1_log_n, &p1_log_plain);
    let p1_ols_neg = ols_fit(&p1_log_n, &p1_log_neg);
    let p1_ols_frob = ols_fit(&p1_log_n, &p1_log_frob);

    // ========================================================================
    // PANEL 2: Positive Control B - Exact Doubling-Free TNAF Scalar Mul
    // ========================================================================
    let mut rng_p2 = SplitMix64::new(s_p2_tnaf);
    let mut p2_rows_json = Vec::new();
    let mut p2_total_targets = 0usize;
    let mut p2_exact_matches = 0usize;
    let mut p2_tnaf_total_doublings = 0u64;
    let mut p2_binary_total_doublings = 0u64;
    let mut p2_non_adjacent_ok = 0usize;

    for curve in &koblitz_curves {
        let mut matches = 0usize;
        let mut non_adj = 0usize;
        let mut sum_bin_dbl = 0u64;
        let mut sum_bin_add = 0u64;
        let mut sum_tnaf_dbl = 0u64;
        let mut sum_tnaf_add = 0u64;
        let mut sum_tnaf_frob = 0u64;
        let mut sum_tnaf_weight = 0usize;

        for _ in 0..p2_tnaf_per_curve {
            let k = 1 + rng_p2.gen_range(curve.order - 1);
            let (p_bin, b_dbl, b_add) = curve.mul_binary(curve.gen, k);
            let (p_tnaf, t_dbl, t_add, t_frob, t_w, ok_na) = curve.mul_tnaf(curve.gen, k);
            if p_bin == p_tnaf {
                matches += 1;
            }
            if ok_na {
                non_adj += 1;
            }
            sum_bin_dbl += b_dbl;
            sum_bin_add += b_add;
            sum_tnaf_dbl += t_dbl;
            sum_tnaf_add += t_add;
            sum_tnaf_frob += t_frob;
            sum_tnaf_weight += t_w;
        }
        p2_total_targets += p2_tnaf_per_curve;
        p2_exact_matches += matches;
        p2_tnaf_total_doublings += sum_tnaf_dbl;
        p2_binary_total_doublings += sum_bin_dbl;
        p2_non_adjacent_ok += non_adj;

        let nf = p2_tnaf_per_curve as f64;
        p2_rows_json.push(format!(
            concat!(
                "{{\"m\":{},\"a\":{},\"order\":{},\"targets\":{},\"exact_matches\":{},\"non_adjacent_ok\":{},",
                "\"tnaf_total_doublings\":{},\"mean_binary_doublings\":{:.3},\"mean_binary_additions\":{:.3},",
                "\"mean_tnaf_additions\":{:.3},\"mean_tnaf_frob_squarings\":{:.3},\"mean_tnaf_weight\":{:.3}}}"
            ),
            curve.field.m, curve.a, curve.order, p2_tnaf_per_curve, matches, non_adj,
            sum_tnaf_dbl, (sum_bin_dbl as f64) / nf, (sum_bin_add as f64) / nf,
            (sum_tnaf_add as f64) / nf, (sum_tnaf_frob as f64) / nf, (sum_tnaf_weight as f64) / nf
        ));
    }

    // ========================================================================
    // PANEL 3A: Prime-Field m = 1 Frobenius Triviality & Base-Change Wall
    // ========================================================================
    let mut rng_p3a_c = SplitMix64::new(s_p3a_curves);
    let mut rng_p3a_p = SplitMix64::new(s_p3a_pts);
    let mut rng_p3a_3 = SplitMix64::new(s_p3a_fp3);
    let mut used_primes = BTreeSet::new();

    // 28 cold curves across 12..18b (4 per bit-length), with exactly 16 curves having p == 1 (mod 3)
    // for exact F_{p^3} = F_p[u]/(u^3 - c) base-change lifting.
    let fp_bit_schedule: [(u32, [u64; 4]); 7] = [
        (12, [1, 1, 1, 2]),
        (13, [1, 1, 1, 2]),
        (14, [1, 1, 2, 2]),
        (15, [1, 1, 2, 2]),
        (16, [1, 1, 2, 2]),
        (17, [1, 1, 2, 2]),
        (18, [1, 1, 2, 2]),
    ];

    let mut fp_curves = Vec::with_capacity(28);
    for (bits, mod3s) in fp_bit_schedule {
        for target_mod3 in mod3s {
            let curve = sample_cold_fp_curve(bits, target_mod3, &mut rng_p3a_c, &mut used_primes);
            fp_curves.push(curve);
        }
    }

    let mut p3a_total_cold_pts = 0usize;
    let mut p3a_fixed_cold_pts = 0usize;
    let mut p3a_curves_nontrivial_orb = 0usize;
    let mut p3a_generic_aut2_curves = 0usize;

    let mut p3a_fp3_curves_audited = 0usize;
    let mut p3a_fp3_base_pts = 0usize;
    let mut p3a_fp3_base_orb1 = 0usize;
    let mut p3a_fp3_ext_pts = 0usize;
    let mut p3a_fp3_ext_orb3 = 0usize;

    let mut p3a_rows_json = Vec::new();
    let mut p3a_fp3_rows_json = Vec::new();

    for (idx, curve) in fp_curves.iter().enumerate() {
        let mut ops = FpOps::default();
        let mut fixed = 0usize;
        for _ in 0..p3_cold_pts {
            let k = 1 + rng_p3a_p.gen_range(curve.order - 1);
            let pt = curve.mul_scalar(curve.gen, k);
            let pi_pt = curve.frobenius_explicit(pt, &mut ops);
            if pi_pt == pt {
                fixed += 1;
            }
        }
        p3a_total_cold_pts += p3_cold_pts;
        p3a_fixed_cold_pts += fixed;
        if fixed != p3_cold_pts {
            p3a_curves_nontrivial_orb += 1;
        }
        let is_generic = curve.j_invariant != 0 && curve.j_invariant != (1728 % curve.p);
        if is_generic {
            p3a_generic_aut2_curves += 1;
        }

        p3a_rows_json.push(format!(
            concat!(
                "{{\"curve_idx\":{},\"bits\":{},\"p\":{},\"p_mod_3\":{},\"a\":{},\"b\":{},\"order\":{},",
                "\"j_invariant\":{},\"aut_size\":{},\"cold_points\":{},\"pi_fixed_points\":{},\"max_orb_pi\":{}}}"
            ),
            idx, curve.bits, curve.p, curve.p % 3, curve.a, curve.b, curve.order,
            curve.j_invariant, if is_generic { 2 } else { 0 },
            p3_cold_pts, fixed, if fixed == p3_cold_pts { 1 } else { 2 }
        ));

        if curve.p % 3 == 1 && p3a_fp3_curves_audited < p3_fp3_curves {
            let fp3 = Fp3Field::new(curve.p);
            let mut base_orb1 = 0usize;
            for _ in 0..p3_fp3_pts {
                let k = 1 + rng_p3a_3.gen_range(curve.order - 1);
                let pt = curve.mul_scalar(curve.gen, k);
                if let FpPoint::Affine(x, y) = pt {
                    let xe = fp3.embed(x);
                    let ye = fp3.embed(y);
                    assert!(fp3.is_on_lifted_curve(curve, xe, ye));
                    if fp3.frobenius_orbit_size(xe, ye) == 1 {
                        base_orb1 += 1;
                    }
                }
            }
            let mut ext_orb3 = 0usize;
            let mut ext_found = 0usize;
            while ext_found < p3_fp3_pts {
                let xr = [
                    rng_p3a_3.gen_range(curve.p),
                    rng_p3a_3.gen_range(curve.p),
                    rng_p3a_3.gen_range(curve.p),
                ];
                if fp3.is_in_base_field(xr) {
                    continue;
                }
                let x2 = fp3.mul(xr, xr);
                let x3 = fp3.mul(x2, xr);
                let rhs = fp3.add(
                    fp3.add(x3, fp3.mul(fp3.embed(curve.a), xr)),
                    fp3.embed(curve.b),
                );
                if let Some(yr) = fp3.sqrt(rhs, &mut rng_p3a_3) {
                    assert!(fp3.is_on_lifted_curve(curve, xr, yr));
                    if fp3.frobenius_orbit_size(xr, yr) == 3 {
                        ext_orb3 += 1;
                    }
                    ext_found += 1;
                }
            }
            p3a_fp3_curves_audited += 1;
            p3a_fp3_base_pts += p3_fp3_pts;
            p3a_fp3_base_orb1 += base_orb1;
            p3a_fp3_ext_pts += p3_fp3_pts;
            p3a_fp3_ext_orb3 += ext_orb3;

            p3a_fp3_rows_json.push(format!(
                "{{\"curve_idx\":{},\"bits\":{},\"p\":{},\"non_cube_c\":{},\"base_pts\":{},\"base_orb1\":{},\"ext_pts\":{},\"ext_orb3\":{}}}",
                idx, curve.bits, curve.p, fp3.c, p3_fp3_pts, base_orb1, p3_fp3_pts, ext_orb3
            ));
        }
    }

    // ========================================================================
    // PANEL 3B: Cold E(F_p) Quotient-Rho Equivalence-Class Ceiling Audit
    // ========================================================================
    let mut rng_p3b_tgt = SplitMix64::new(s_p3b_targets);
    let mut rng_p3b_wlk = SplitMix64::new(s_p3b_walks);

    let mut p3b_rows_json = Vec::new();
    let mut p3b_total_targets = 0usize;
    let mut p3b_plain_verified = 0usize;
    let mut p3b_neg_verified = 0usize;
    let mut p3b_frob_verified = 0usize;
    let mut p3b_max_peak_bytes = 0usize;

    let mut norm_plain_all = Vec::new();
    let mut norm_neg_all = Vec::new();
    let mut norm_frob_all = Vec::new();
    let mut fmul_neg_all = Vec::new();
    let mut fmul_frob_all = Vec::new();

    let mut p3b_log_n = Vec::new();
    let mut p3b_log_plain = Vec::new();
    let mut p3b_log_neg = Vec::new();
    let mut p3b_log_frob = Vec::new();

    for (idx, curve) in fp_curves.iter().enumerate() {
        let sqrt_n = (curve.order as f64).sqrt();
        let mut s_plain = 0.0f64;
        let mut s_neg = 0.0f64;
        let mut s_frob = 0.0f64;
        let mut f_plain = 0.0f64;
        let mut f_neg = 0.0f64;
        let mut f_frob = 0.0f64;
        let mut ms_plain = 0.0f64;
        let mut ms_neg = 0.0f64;
        let mut ms_frob = 0.0f64;

        for _ in 0..p3_rho_targets {
            let k_sec = 2 + rng_p3b_tgt.gen_range(curve.order - 3);
            let q = curve.mul_scalar(curve.gen, k_sec);
            let w_seed = rng_p3b_wlk.next_u64();

            let rp = fp_pollard_rho(curve, q, QuotientMode::Plain, p1_walk_w, w_seed);
            let rn = fp_pollard_rho(curve, q, QuotientMode::Neg, p1_walk_w, w_seed);
            let rf = fp_pollard_rho(curve, q, QuotientMode::FrobNeg, p1_walk_w, w_seed);

            assert!(rp.verified && rp.k_rec == k_sec);
            assert!(rn.verified && rn.k_rec == k_sec);
            assert!(rf.verified && rf.k_rec == k_sec);
            // Exact step identity because pi(P) == P on 100% of E(F_p) points:
            assert_eq!(rn.steps, rf.steps);

            p3b_total_targets += 1;
            p3b_plain_verified += 1;
            p3b_neg_verified += 1;
            p3b_frob_verified += 1;
            p3b_max_peak_bytes = p3b_max_peak_bytes.max(rp.peak_bytes).max(rn.peak_bytes).max(rf.peak_bytes);

            s_plain += rp.steps as f64;
            s_neg += rn.steps as f64;
            s_frob += rf.steps as f64;
            f_plain += rp.fmul as f64;
            f_neg += rn.fmul as f64;
            f_frob += rf.fmul as f64;
            ms_plain += rp.wall_ms;
            ms_neg += rn.wall_ms;
            ms_frob += rf.wall_ms;

            norm_plain_all.push((rp.steps as f64) / sqrt_n);
            norm_neg_all.push((rn.steps as f64) / sqrt_n);
            norm_frob_all.push((rf.steps as f64) / sqrt_n);
            fmul_neg_all.push(rn.fmul as f64);
            fmul_frob_all.push(rf.fmul as f64);
        }

        let tf = p3_rho_targets as f64;
        let mp = s_plain / tf;
        let mn = s_neg / tf;
        let mf = s_frob / tf;
        p3b_log_n.push((curve.order as f64).log2());
        p3b_log_plain.push(mp.log2());
        p3b_log_neg.push(mn.log2());
        p3b_log_frob.push(mf.log2());

        p3b_rows_json.push(format!(
            concat!(
                "{{\"curve_idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"targets\":{},",
                "\"mean_plain_steps\":{:.3},\"mean_neg_steps\":{:.3},\"mean_frob_neg_steps\":{:.3},",
                "\"ratio_plain_over_neg\":{:.4},\"ratio_neg_over_frob_neg\":{:.4},",
                "\"mean_plain_fmul\":{:.1},\"mean_neg_fmul\":{:.1},\"mean_frob_neg_fmul\":{:.1},",
                "\"fmul_overhead_frob_over_neg\":{:.4},",
                "\"mean_plain_ms\":{:.4},\"mean_neg_ms\":{:.4},\"mean_frob_neg_ms\":{:.4}}}"
            ),
            idx, curve.bits, curve.p, curve.order, p3_rho_targets,
            mp, mn, mf, mp / mn, mn / mf,
            f_plain / tf, f_neg / tf, f_frob / tf, f_frob / f_neg,
            ms_plain / tf, ms_neg / tf, ms_frob / tf
        ));
    }

    let p3b_ols_plain = ols_fit(&p3b_log_n, &p3b_log_plain);
    let p3b_ols_neg = ols_fit(&p3b_log_n, &p3b_log_neg);
    let p3b_ols_frob = ols_fit(&p3b_log_n, &p3b_log_frob);

    let mean_norm_plain = norm_plain_all.iter().sum::<f64>() / (norm_plain_all.len() as f64);
    let mean_norm_neg = norm_neg_all.iter().sum::<f64>() / (norm_neg_all.len() as f64);
    let mean_norm_frob = norm_frob_all.iter().sum::<f64>() / (norm_frob_all.len() as f64);

    let fp_neg_speedup = mean_norm_plain / mean_norm_neg;
    let fp_frob_over_neg_ratio = mean_norm_neg / mean_norm_frob;
    let fp_frob_bits_gained = fp_frob_over_neg_ratio.log2();
    let fp_neg_bits_gained = fp_neg_speedup.log2();
    let welch_z_plain_vs_neg = welch_z(&norm_plain_all, &norm_neg_all);
    let welch_z_neg_vs_frob = welch_z(&norm_neg_all, &norm_frob_all);
    let mean_fmul_overhead_frob =
        fmul_frob_all.iter().sum::<f64>() / fmul_neg_all.iter().sum::<f64>();

    let total_wall_s = t_total.elapsed().as_secs_f64();

    let json_out = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-KOBLITZ-SUBFIELD-FROBENIUS-TAU-ORBIT-EC-WALL-20261225\",\n",
            "  \"experiment_id\": \"EXP-PKOB-001\",\n",
            "  \"total_wall_s\": {:.4},\n",
            "  \"panel1_summary\": {{\n",
            "    \"curves\": {},\n",
            "    \"orbit_audit_points\": {},\n",
            "    \"eigen_verified\": {},\n",
            "    \"char_eq_verified\": {},\n",
            "    \"orbit_2m_verified\": {},\n",
            "    \"total_targets\": {},\n",
            "    \"plain_verified\": {},\n",
            "    \"neg_verified\": {},\n",
            "    \"frob_neg_verified\": {},\n",
            "    \"max_peak_bytes\": {},\n",
            "    \"m17_speedup_frob_over_neg\": {:.4},\n",
            "    \"m17_speedup_frob_over_plain\": {:.4},\n",
            "    \"m19_speedup_frob_over_neg\": {:.4},\n",
            "    \"m19_speedup_frob_over_plain\": {:.4},\n",
            "    \"ols_plain_steps\": {},\n",
            "    \"ols_neg_steps\": {},\n",
            "    \"ols_frob_neg_steps\": {}\n",
            "  }},\n",
            "  \"panel1_rows\": [\n    {}\n  ],\n",
            "  \"panel2_summary\": {{\n",
            "    \"total_targets\": {},\n",
            "    \"exact_matches\": {},\n",
            "    \"non_adjacent_ok\": {},\n",
            "    \"tnaf_total_doublings\": {},\n",
            "    \"binary_total_doublings\": {}\n",
            "  }},\n",
            "  \"panel2_rows\": [\n    {}\n  ],\n",
            "  \"panel3a_summary\": {{\n",
            "    \"cold_curves\": {},\n",
            "    \"generic_aut2_curves\": {},\n",
            "    \"cold_points_tested\": {},\n",
            "    \"pi_fixed_points\": {},\n",
            "    \"curves_with_nontrivial_orb_pi\": {},\n",
            "    \"fp3_curves_lifted\": {},\n",
            "    \"fp3_base_points_tested\": {},\n",
            "    \"fp3_base_points_orb1\": {},\n",
            "    \"fp3_ext_points_tested\": {},\n",
            "    \"fp3_ext_points_orb3\": {}\n",
            "  }},\n",
            "  \"panel3a_rows\": [\n    {}\n  ],\n",
            "  \"panel3a_fp3_rows\": [\n    {}\n  ],\n",
            "  \"panel3b_summary\": {{\n",
            "    \"curves\": {},\n",
            "    \"total_targets\": {},\n",
            "    \"plain_verified\": {},\n",
            "    \"neg_verified\": {},\n",
            "    \"frob_neg_verified\": {},\n",
            "    \"max_peak_bytes\": {},\n",
            "    \"mean_norm_plain\": {:.4},\n",
            "    \"mean_norm_neg\": {:.4},\n",
            "    \"mean_norm_frob_neg\": {:.4},\n",
            "    \"neg_speedup_over_plain\": {:.4},\n",
            "    \"neg_bits_gained\": {:.4},\n",
            "    \"frob_speedup_over_neg\": {:.6},\n",
            "    \"frob_bits_gained\": {:.6},\n",
            "    \"welch_z_plain_vs_neg\": {:.4},\n",
            "    \"welch_z_neg_vs_frob\": {:.4},\n",
            "    \"fmul_overhead_frob_over_neg\": {:.4},\n",
            "    \"ols_plain_steps\": {},\n",
            "    \"ols_neg_steps\": {},\n",
            "    \"ols_frob_neg_steps\": {}\n",
            "  }},\n",
            "  \"panel3b_rows\": [\n    {}\n  ]\n",
            "}}\n"
        ),
        total_wall_s,
        koblitz_curves.len(),
        p1_total_orb_pts,
        p1_verified_eigen,
        p1_verified_char_eq,
        p1_verified_orb_2m,
        p1_total_targets,
        p1_plain_verified,
        p1_neg_verified,
        p1_frob_verified,
        p1_max_peak_bytes,
        m17_neg_over_frob,
        m17_plain_over_frob,
        m19_neg_over_frob,
        m19_plain_over_frob,
        fmt_ols(&p1_ols_plain),
        fmt_ols(&p1_ols_neg),
        fmt_ols(&p1_ols_frob),
        p1_rows_json.join(",\n    "),
        p2_total_targets,
        p2_exact_matches,
        p2_non_adjacent_ok,
        p2_tnaf_total_doublings,
        p2_binary_total_doublings,
        p2_rows_json.join(",\n    "),
        fp_curves.len(),
        p3a_generic_aut2_curves,
        p3a_total_cold_pts,
        p3a_fixed_cold_pts,
        p3a_curves_nontrivial_orb,
        p3a_fp3_curves_audited,
        p3a_fp3_base_pts,
        p3a_fp3_base_orb1,
        p3a_fp3_ext_pts,
        p3a_fp3_ext_orb3,
        p3a_rows_json.join(",\n    "),
        p3a_fp3_rows_json.join(",\n    "),
        fp_curves.len(),
        p3b_total_targets,
        p3b_plain_verified,
        p3b_neg_verified,
        p3b_frob_verified,
        p3b_max_peak_bytes,
        mean_norm_plain,
        mean_norm_neg,
        mean_norm_frob,
        fp_neg_speedup,
        fp_neg_bits_gained,
        fp_frob_over_neg_ratio,
        fp_frob_bits_gained,
        welch_z_plain_vs_neg,
        welch_z_neg_vs_frob,
        mean_fmul_overhead_frob,
        fmt_ols(&p3b_ols_plain),
        fmt_ols(&p3b_ols_neg),
        fmt_ols(&p3b_ols_frob),
        p3b_rows_json.join(",\n    "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json_out).expect("failed to write results.json");
    println!(
        "Wave 105C done in {:.3}s | P1: {}/{} Koblitz solves (m=19 {:.2}x over plain, {:.2}x over neg) | P2: {}/{} TNAF (0 doublings) | P3A: {}/{} Fp fixed, {}/{} Fp3 base orb=1 vs {}/{} ext orb=3 | P3B: {}/{} Fp rho (neg {:.2}x, frob/neg {:.4}x, Z={:.3})",
        total_wall_s,
        p1_frob_verified, p1_total_targets, m19_plain_over_frob, m19_neg_over_frob,
        p2_exact_matches, p2_total_targets,
        p3a_fixed_cold_pts, p3a_total_cold_pts,
        p3a_fp3_base_orb1, p3a_fp3_base_pts,
        p3a_fp3_ext_orb3, p3a_fp3_ext_pts,
        p3b_frob_verified, p3b_total_targets, fp_neg_speedup, fp_frob_over_neg_ratio, welch_z_neg_vs_frob
    );
}
