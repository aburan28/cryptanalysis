#![forbid(unsafe_code)]

mod curves;
mod field;
mod panels;

use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::time::Instant;

use field::{parse_json_u64, parse_json_u64_array};
use panels::{run_panel1, run_panel2, run_panel3, Panel1Result, Panel2Result, Panel3Result, SeedsConfig};

fn load_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsConfig {
        master_seed: parse_json_u64(&text, "master_seed"),
        panel1_icart_curves: parse_json_u64(&text, "panel1_icart_curves"),
        panel1_sswu_curves: parse_json_u64(&text, "panel1_sswu_curves"),
        panel1_ell2_curves: parse_json_u64(&text, "panel1_ell2_curves"),
        panel1_sampling: parse_json_u64(&text, "panel1_sampling"),
        panel1_large_curves: parse_json_u64(&text, "panel1_large_curves"),
        panel1_large_samples: parse_json_u64(&text, "panel1_large_samples"),
        panel2_sw_curves: parse_json_u64(&text, "panel2_sw_curves"),
        panel2_ell2_curves: parse_json_u64(&text, "panel2_ell2_curves"),
        panel2_leakage_scalars: parse_json_u64(&text, "panel2_leakage_scalars"),
        panel2_relation_targets: parse_json_u64(&text, "panel2_relation_targets"),
        panel2_degree_witnesses: parse_json_u64(&text, "panel2_degree_witnesses"),
        panel3_closure_pairs: parse_json_u64(&text, "panel3_closure_pairs"),
        panel3_rho_sw_curves: parse_json_u64(&text, "panel3_rho_sw_curves"),
        panel3_rho_ell2_curves: parse_json_u64(&text, "panel3_rho_ell2_curves"),
        panel3_rho_targets: parse_json_u64(&text, "panel3_rho_targets"),
        panel3_rho_walks: parse_json_u64(&text, "panel3_rho_walks"),
        exhaustive_bits: parse_json_u64_array(&text, "exhaustive_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        convolution_bits: parse_json_u64_array(&text, "convolution_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        chi2_sample_multiplier: parse_json_u64(&text, "chi2_sample_multiplier"),
        large_membership_bits: parse_json_u64_array(&text, "large_membership_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        large_samples_per_curve: parse_json_u64(&text, "large_samples_per_curve"),
        panel2_bit_schedule: parse_json_u64_array(&text, "bit_schedule")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        leakage_scalars_per_curve: parse_json_u64(&text, "leakage_scalars_per_curve") as usize,
        relation_targets_per_curve: parse_json_u64(&text, "relation_targets_per_curve") as usize,
        degree_check_witnesses_per_map: parse_json_u64(&text, "degree_check_witnesses_per_map")
            as usize,
        closure_pairs_per_curve: parse_json_u64(&text, "closure_pairs_per_curve") as usize,
        rho_bits: parse_json_u64_array(&text, "rho_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        rho_targets_per_bit: parse_json_u64_array(&text, "rho_targets_per_bit")
            .into_iter()
            .map(|v| v as usize)
            .collect(),
        rho_walk_width: parse_json_u64(&text, "rho_walk_width") as usize,
    }
}

fn emit_json(
    cfg: &SeedsConfig,
    p1: &Panel1Result,
    p2: &Panel2Result,
    p3: &Panel3Result,
    wall_s: f64,
) -> String {
    let mut s = String::with_capacity(32768);
    writeln!(s, "{{").unwrap();
    writeln!(s, "  \"study_id\": \"PRIME-HASH-TO-CURVE-ICART-SSWU-ELLIGATOR-20261225\",").unwrap();
    writeln!(s, "  \"master_seed\": {},", cfg.master_seed).unwrap();
    writeln!(s, "  \"wall_s\": {:.6},", wall_s).unwrap();

    // Panel 1 summary
    writeln!(s, "  \"panel1_summary\": {{").unwrap();
    writeln!(s, "    \"exhaustive_curves\": {},", p1.exhaustive_rows.len()).unwrap();
    writeln!(s, "    \"large_curves\": {},", p1.large_rows.len()).unwrap();
    writeln!(s, "    \"total_on_curve_ok\": {},", p1.total_on_curve_ok).unwrap();
    writeln!(s, "    \"total_on_curve_tested\": {},", p1.total_on_curve_tested).unwrap();
    writeln!(s, "    \"total_invert_mismatches\": {},", p1.total_invert_mismatches).unwrap();
    writeln!(s, "    \"min_single_z_chi2\": {:.6},", p1.min_single_z_chi2).unwrap();
    writeln!(s, "    \"max_conv_z_chi2\": {:.6},", p1.max_conv_z_chi2).unwrap();
    writeln!(s, "    \"max_conv_tvd\": {:.6},", p1.max_conv_tvd).unwrap();
    writeln!(s, "    \"min_conv_coverage\": {:.6}", p1.min_conv_coverage).unwrap();
    writeln!(s, "  }},").unwrap();

    writeln!(s, "  \"panel1_exhaustive\": [").unwrap();
    for (i, r) in p1.exhaustive_rows.iter().enumerate() {
        let comma = if i + 1 < p1.exhaustive_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"map\": \"{}\", \"bits\": {}, \"p\": {}, \"group_order\": {}, \"on_curve_ok\": {}, \"on_curve_total\": {}, \"coverage_frac\": {:.6}, \"hist\": [{}, {}, {}, {}, {}, {}], \"single_tvd\": {:.6}, \"single_chi2\": {:.4}, \"single_z_chi2\": {:.4}, \"invert_exact_mismatches\": {}, \"has_conv\": {}, \"conv_coverage_frac\": {:.6}, \"conv_tvd\": {:.6}, \"conv_tvd_collapse_ratio\": {:.4}, \"conv_chi2\": {:.4}, \"conv_z_chi2\": {:.4}}}{}",
            r.map_name,
            r.bits,
            r.p,
            r.group_order,
            r.on_curve_ok,
            r.on_curve_total,
            r.coverage_frac,
            r.hist[0],
            r.hist[1],
            r.hist[2],
            r.hist[3],
            r.hist[4],
            r.hist[5],
            r.single_tvd,
            r.single_chi2,
            r.single_z_chi2,
            r.invert_exact_mismatches,
            r.has_conv,
            r.conv_coverage_frac,
            r.conv_tvd,
            r.conv_tvd_collapse_ratio,
            r.conv_chi2,
            r.conv_z_chi2,
            comma
        )
        .unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel1_large_membership\": [").unwrap();
    for (i, r) in p1.large_rows.iter().enumerate() {
        let comma = if i + 1 < p1.large_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"map\": \"{}\", \"bits\": {}, \"p\": {}, \"group_order\": {}, \"tested\": {}, \"on_curve_ok\": {}}}{}",
            r.map_name, r.bits, r.p, r.group_order, r.tested, r.on_curve_ok, comma
        )
        .unwrap();
    }
    writeln!(s, "  ],").unwrap();

    // Panel 2 summary
    writeln!(s, "  \"panel2_summary\": {{").unwrap();
    writeln!(s, "    \"sw_curves\": {},", p2.sw_curves.len()).unwrap();
    writeln!(s, "    \"ell2_curves\": {},", p2.ell2_curves.len()).unwrap();
    writeln!(s, "    \"total_roundtrip_ok\": {},", p2.total_roundtrip_ok).unwrap();
    writeln!(s, "    \"total_roundtrip_checked\": {},", p2.total_roundtrip_checked).unwrap();
    writeln!(s, "    \"planted_control_mi_bits\": {:.6},", p2.planted_control_mi_bits).unwrap();
    writeln!(s, "    \"planted_control_auc\": {:.6},", p2.planted_control_auc).unwrap();
    writeln!(s, "    \"planted_control_z\": {:.4},", p2.planted_control_z).unwrap();
    writeln!(s, "    \"leakage_cell_count\": {},", p2.leakage_cells.len()).unwrap();
    writeln!(s, "    \"max_mi_bits\": {:.6},", p2.max_mi_bits).unwrap();
    writeln!(s, "    \"mean_mi_bits\": {:.6},", p2.mean_mi_bits).unwrap();
    writeln!(s, "    \"min_auc\": {:.6},", p2.min_auc).unwrap();
    writeln!(s, "    \"max_auc\": {:.6},", p2.max_auc).unwrap();
    writeln!(s, "    \"mean_abs_z\": {:.4},", p2.mean_abs_z).unwrap();
    writeln!(s, "    \"max_abs_z\": {:.4}", p2.max_abs_z).unwrap();
    writeln!(s, "  }},").unwrap();

    writeln!(s, "  \"panel2_leakage_cells\": [").unwrap();
    for (i, c) in p2.leakage_cells.iter().enumerate() {
        let comma = if i + 1 < p2.leakage_cells.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"map\": \"{}\", \"observable\": \"{}\", \"scalar_prop\": \"{}\", \"n_samples\": {}, \"mi_bits\": {:.6}, \"auc\": {:.6}, \"z_score\": {:.4}}}{}",
            c.map_name, c.observable, c.scalar_prop, c.n_samples, c.mi_bits, c.auc, c.z_score, comma
        )
        .unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel2_relation_density\": [").unwrap();
    for (i, r) in p2.relation_summaries.iter().enumerate() {
        let comma = if i + 1 < p2.relation_summaries.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"map\": \"{}\", \"curves\": {}, \"total_targets\": {}, \"hits_bu\": {}, \"hits_bx\": {}, \"ratio_bu_over_bx\": {:.6}, \"z_diff\": {:.4}, \"s3_zero_verified\": {}, \"s3_zero_total\": {}}}{}",
            r.map_name,
            r.curves,
            r.total_targets,
            r.hits_bu,
            r.hits_bx,
            r.ratio_bu_over_bx,
            r.z_diff,
            r.s3_zero_verified,
            r.s3_zero_total,
            comma
        )
        .unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel2_degree_inflation\": [").unwrap();
    for (i, r) in p2.degree_rows.iter().enumerate() {
        let comma = if i + 1 < p2.degree_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"name\": \"{}\", \"deg_u1\": {}, \"deg_u2\": {}, \"total_deg\": {}, \"inflation_factor_vs_s3\": {:.4}, \"witness_zeros\": {}, \"witness_total\": {}}}{}",
            r.name,
            r.deg_u1,
            r.deg_u2,
            r.total_deg,
            r.inflation_factor_vs_s3,
            r.witness_zeros,
            r.witness_total,
            comma
        )
        .unwrap();
    }
    writeln!(s, "  ],").unwrap();

    // Panel 3
    writeln!(s, "  \"panel3_summary\": {{").unwrap();
    writeln!(s, "    \"max_closure_abs_z\": {:.4},", p3.max_closure_abs_z).unwrap();
    writeln!(s, "    \"total_rho_verified\": {},", p3.total_rho_verified).unwrap();
    writeln!(s, "    \"total_rho_targets\": {}", p3.total_rho_targets).unwrap();
    writeln!(s, "  }},").unwrap();

    writeln!(s, "  \"panel3_closure\": [").unwrap();
    for (i, r) in p3.closure_summaries.iter().enumerate() {
        let comma = if i + 1 < p3.closure_summaries.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"map\": \"{}\", \"total_pairs\": {}, \"sum_in_im\": {}, \"p_sum_given_im\": {:.6}, \"uncond_in_im\": {}, \"p_uncond_im\": {:.6}, \"z_diff\": {:.4}}}{}",
            r.map_name,
            r.total_pairs,
            r.sum_in_im,
            r.p_sum_given_im,
            r.uncond_in_im,
            r.p_uncond_im,
            r.z_diff,
            comma
        )
        .unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel3_rho_arms\": [").unwrap();
    for (i, a) in p3.rho_arms.iter().enumerate() {
        let comma = if i + 1 < p3.rho_arms.len() { "," } else { "" };
        writeln!(s, "    {{").unwrap();
        writeln!(s, "      \"arm\": \"{}\",", a.arm_name).unwrap();
        writeln!(s, "      \"total_targets\": {},", a.total_targets).unwrap();
        writeln!(s, "      \"total_verified\": {},", a.total_verified).unwrap();
        writeln!(s, "      \"ols_alpha_ec\": {:.6},", a.ols_alpha_ec).unwrap();
        writeln!(s, "      \"ols_alpha_fmul\": {:.6},", a.ols_alpha_fmul).unwrap();
        writeln!(s, "      \"mean_s_norm\": {:.6},", a.mean_s_norm).unwrap();
        writeln!(s, "      \"overall_ec_ratio_vs_std\": {:.6},", a.overall_ec_ratio_vs_std).unwrap();
        writeln!(s, "      \"overall_fmul_ratio_vs_std\": {:.6},", a.overall_fmul_ratio_vs_std).unwrap();
        writeln!(s, "      \"by_bit\": [").unwrap();
        for (j, b) in a.by_bit.iter().enumerate() {
            let bc = if j + 1 < a.by_bit.len() { "," } else { "" };
            writeln!(
                s,
                "        {{\"bits\": {}, \"targets\": {}, \"verified\": {}, \"mean_log2_n\": {:.4}, \"mean_ec_ops\": {:.4}, \"mean_s_norm\": {:.4}, \"mean_fmul_ops\": {:.4}, \"ratio_ec_vs_std\": {:.4}, \"ratio_fmul_vs_std\": {:.4}}}{}",
                b.bits,
                b.targets,
                b.verified,
                b.mean_log2_n,
                b.mean_ec_ops,
                b.mean_s_norm,
                b.mean_fmul_ops,
                b.ratio_ec_vs_std,
                b.ratio_fmul_vs_std,
                bc
            )
            .unwrap();
        }
        writeln!(s, "      ]").unwrap();
        writeln!(s, "    }}{}", comma).unwrap();
    }
    writeln!(s, "  ]").unwrap();
    writeln!(s, "}}").unwrap();
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(args[i].clone());
            }
            "--out" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("missing --seeds");
    let out_path = out_path.expect("missing --out");

    let t0 = Instant::now();
    let cfg = load_seeds(Path::new(&seeds_path));
    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg);
    let p3 = run_panel3(&cfg, &p2.sw_curves, &p2.ell2_curves);
    let wall_s = t0.elapsed().as_secs_f64();

    // Enforce hard invalidation gates
    assert_eq!(
        p1.total_on_curve_ok, p1.total_on_curve_tested,
        "off-curve point detected in Panel 1"
    );
    assert_eq!(
        p1.total_invert_mismatches, 0,
        "preimage inversion exhaustive mismatch in Panel 1"
    );
    assert!(
        p1.min_single_z_chi2 > 50.0,
        "single-map positive control failed > 50 sigma"
    );
    assert!(
        (p1.min_conv_coverage - 1.0).abs() < 1e-12,
        "two-map convolution failed 100% coverage"
    );
    assert_eq!(
        p2.total_roundtrip_ok, p2.total_roundtrip_checked,
        "preimage round-trip failure in Panel 2"
    );
    assert_eq!(
        p3.total_rho_verified, p3.total_rho_targets,
        "Pollard rho verification failure in Panel 3"
    );

    let json = emit_json(&cfg, &p1, &p2, &p3, wall_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create out dir");
    }
    fs::write(&out_path, json).expect("failed to write results.json");

    println!(
        "Wave 74B complete in {:.3}s | P1 on-curve {}/{} min_Z={:.1} conv_cov={:.4} max_conv_TVD={:.5} | P2 roundtrip {}/{} planted_Z={:.1} max_MI={:.6} AUC=[{:.4},{:.4}] | P3 closure_max|Z|={:.3} rho {}/{}",
        wall_s,
        p1.total_on_curve_ok,
        p1.total_on_curve_tested,
        p1.min_single_z_chi2,
        p1.min_conv_coverage,
        p1.max_conv_tvd,
        p2.total_roundtrip_ok,
        p2.total_roundtrip_checked,
        p2.planted_control_z,
        p2.max_mi_bits,
        p2.min_auc,
        p2.max_auc,
        p3.max_closure_abs_z,
        p3.total_rho_verified,
        p3.total_rho_targets
    );
}

#[cfg(test)]
mod tests {
    use crate::curves::{generate_ell2_curve, generate_sw_curve, Point};
    use crate::field::{
        build_cleared_s3_pullback, icart_single_resultant_u1, is_prime_u64, mod_add, mod_cbrt_p2mod3,
        mod_inv, mod_mul, mod_neg, mod_sqrt, poly_roots_fp, Poly, SplitMix64,
    };

    #[test]
    fn test_field_roots_and_primality() {
        assert!(is_prime_u64(101));
        assert!(is_prime_u64(65537));
        assert!(!is_prime_u64(1001));
        let p = 1019u64; // 1019 == 2 mod 3, 3 mod 4
        assert_eq!(p % 3, 2);
        for a in [0u64, 1, 2, 17, 500, 1018] {
            let r = mod_cbrt_p2mod3(a, p);
            assert_eq!(mod_mul(mod_mul(r, r, p), r, p), a);
        }
        for a in 0..50u64 {
            let sq = mod_mul(a, a, p);
            let s = mod_sqrt(sq, p).unwrap();
            assert_eq!(mod_mul(s, s, p), sq);
        }
        // Test Cantor-Zassenhaus on (u - 3)(u - 17)(u - 42)(u - 101)
        let f = Poly::from_coeffs(vec![p - 3, 1], p)
            .mul(&Poly::from_coeffs(vec![p - 17, 1], p), p)
            .mul(&Poly::from_coeffs(vec![p - 42, 1], p), p)
            .mul(&Poly::from_coeffs(vec![p - 101, 1], p), p);
        assert_eq!(poly_roots_fp(&f, p), vec![3, 17, 42, 101]);
    }

    #[test]
    fn test_icart_sswu_exact_algebraic_identities_and_inversion() {
        let mut rng = SplitMix64::new(12345);
        let c = generate_sw_curve(9, true, &mut rng);
        let p = c.p;
        assert_eq!(p % 3, 2);
        let mut icart_im = std::collections::HashMap::<Point, Vec<u64>>::new();
        let mut sswu_im = std::collections::HashMap::<Point, Vec<u64>>::new();
        for u in 0..p {
            let pi = c.icart_map(u);
            assert!(c.is_on_curve(pi));
            icart_im.entry(pi).or_default().push(u);

            let ps = c.sswu_map(u);
            assert!(c.is_on_curve(ps));
            sswu_im.entry(ps).or_default().push(u);
            // Verify SSWU algebraic identity g(x2) = (Z u^2)^3 g(x1)
            let t = mod_mul(c.z_sswu, mod_mul(u, u, p), p);
            let tv1 = mod_add(mod_mul(t, t, p), t, p);
            if tv1 != 0 {
                let x1 = mod_mul(
                    mod_neg(mod_mul(c.b, mod_inv(c.a, p).unwrap(), p), p),
                    mod_add(1, mod_inv(tv1, p).unwrap(), p),
                    p,
                );
                let x2 = mod_mul(t, x1, p);
                let t3 = mod_mul(t, mod_mul(t, t, p), p);
                assert_eq!(c.rhs(x2), mod_mul(t3, c.rhs(x1), p));
            }
        }
        for (pt, us) in &icart_im {
            assert_eq!(&c.icart_invert(*pt), us);
        }
        for (pt, us) in &sswu_im {
            assert_eq!(&c.sswu_invert(*pt), us);
        }
        let ic_cov = (icart_im.len() as f64) / (c.n as f64);
        let ss_cov = (sswu_im.len() as f64) / (c.n as f64);
        assert!(ic_cov > 0.50 && ic_cov < 0.75, "icart cov={ic_cov}");
        assert!(ss_cov > 0.25 && ss_cov < 0.55, "sswu cov={ss_cov}");
    }

    #[test]
    fn test_elligator2_exact_identity_and_inversion() {
        let mut rng = SplitMix64::new(67890);
        let c = generate_ell2_curve(9, &mut rng);
        let p = c.p;
        let mut im = std::collections::HashMap::<Point, Vec<u64>>::new();
        for u in 0..p {
            let pt = c.ell2_map(u);
            assert!(c.is_on_curve(pt));
            im.entry(pt).or_default().push(u);
            // Verify Elligator 2 identity g(x2) = (Z u^2) g(x1)
            let zu2 = mod_mul(c.z, mod_mul(u, u, p), p);
            let denom = mod_add(1, zu2, p);
            if denom != 0 {
                let x1 = mod_mul(mod_neg(c.a, p), mod_inv(denom, p).unwrap(), p);
                let x2 = mod_add(mod_neg(c.a, p), mod_neg(x1, p), p);
                assert_eq!(x2, mod_mul(zu2, x1, p));
                assert_eq!(c.rhs(x2), mod_mul(zu2, c.rhs(x1), p));
            }
        }
        for (pt, us) in &im {
            assert_eq!(&c.ell2_invert(*pt), us);
        }
        let cov = (im.len() as f64) / (c.full_order as f64);
        assert!(cov > 0.42 && cov < 0.58, "ell2 cov={cov}");
    }

    #[test]
    fn test_s3_pullback_degree_inflation() {
        let mut rng = SplitMix64::new(4242);
        let sw = generate_sw_curve(10, true, &mut rng);
        let p = sw.p;
        let p1 = sw.icart_map(7);
        let p2 = sw.icart_map(13);
        let q = sw.add(p1, p2);
        let (Point::Aff(x1, _), Point::Aff(x2, _), Point::Aff(xq, _)) = (p1, p2, q) else {
            panic!("expected affine points");
        };
        assert_eq!(sw.semaev_s3(x1, x2, xq), 0);

        let id = build_cleared_s3_pullback(&[0, 1], &[1], &[0, 1], &[1], sw.a, sw.b, xq, p);
        assert_eq!(id.degrees(), (2, 2, 4));
        assert_eq!(id.eval(x1, x2, p), 0);

        let c_fac = mod_neg(mod_mul(sw.b, mod_inv(sw.a, p).unwrap(), p), p);
        let z = sw.z_sswu;
        let z2 = mod_mul(z, z, p);
        let n_s = vec![c_fac, 0, mod_mul(c_fac, z, p), 0, mod_mul(c_fac, z2, p)];
        let d_s1 = vec![0, 0, z, 0, z2];
        let sswu_p = build_cleared_s3_pullback(&n_s, &d_s1, &n_s, &d_s1, sw.a, sw.b, xq, p);
        assert_eq!(sswu_p.degrees(), (8, 8, 16));

        let res = icart_single_resultant_u1(sw.a, sw.b, x2, xq, p);
        assert_eq!(res.deg(), Some(16));
        assert_eq!(res.eval(7, p), 0);
    }

    #[test]
    fn test_bsgs_20bit_curve_generation() {
        let mut rng = SplitMix64::new(987654);
        let sw20 = generate_sw_curve(20, true, &mut rng);
        assert!(is_prime_u64(sw20.n));
        assert_eq!(sw20.mul(sw20.n, sw20.gen), Point::Inf);
        assert!(sw20.is_on_curve(sw20.icart_map(12345)));
        assert!(sw20.is_on_curve(sw20.sswu_map(12345)));

        let ell20 = generate_ell2_curve(20, &mut rng);
        assert!(is_prime_u64(ell20.n));
        assert_eq!(ell20.mul(ell20.n, ell20.gen_n), Point::Inf);
        assert!(ell20.is_on_curve(ell20.ell2_map(12345)));
    }
}
