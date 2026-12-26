#![forbid(unsafe_code)]

mod ec;
mod math;
mod panel1_nfs;
mod panel2_ec;
mod prng;
mod stats;

use crate::panel1_nfs::{run_panel1, Panel1Output};
use crate::panel2_ec::{run_panel2, Panel2Output};
use crate::prng::SeedConfig;
use crate::stats::OlsFit;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}, \"r_squared\": {:.6}, \"ops30\": {:.2}, \"n\": {}}}",
        f.slope, f.intercept, f.ci_low, f.ci_high, f.r_squared, f.ops30, f.n
    )
}

fn render_json(p1: &Panel1Output, p2: &Panel2Output, total_wall_s: f64) -> String {
    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"PRIME-NFS-TWO-SIDE-SCHIROKAUER-VS-EC-LIFT-20261225\",\n");
    s.push_str(&format!("  \"total_wall_s\": {:.4},\n", total_wall_s));

    // Panel 1 summary
    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"total_instances\": {},\n", p1.total_instances));
    s.push_str(&format!("    \"total_nfs_verified\": {},\n", p1.total_nfs_verified));
    s.push_str(&format!(
        "    \"total_single_ic_verified\": {},\n",
        p1.total_single_ic_verified
    ));
    s.push_str(&format!("    \"total_rho_verified\": {},\n", p1.total_rho_verified));
    s.push_str(&format!(
        "    \"total_schirokauer_pairs\": {},\n",
        p1.total_schirokauer_pairs
    ));
    s.push_str(&format!(
        "    \"total_schirokauer_exact\": {},\n",
        p1.total_schirokauer_exact
    ));
    s.push_str(&format!(
        "    \"total_nfs_relations\": {},\n",
        p1.total_nfs_relations
    ));
    s.push_str(&format!(
        "    \"total_nfs_relations_verified\": {},\n",
        p1.total_nfs_relations_verified
    ));
    s.push_str(&format!("    \"ablation_tested\": {},\n", p1.ablation_tested));
    s.push_str(&format!(
        "    \"ablation_failed_without_schirokauer\": {},\n",
        p1.ablation_failed_without_schirokauer
    ));
    s.push_str(&format!(
        "    \"overall_mean_rat_bit_ratio\": {:.6},\n",
        p1.overall_mean_rat_bit_ratio
    ));
    s.push_str(&format!(
        "    \"overall_mean_alg_bit_ratio\": {:.6},\n",
        p1.overall_mean_alg_bit_ratio
    ));
    s.push_str(&format!("    \"nfs_ols\": {},\n", fmt_ols(&p1.nfs_ols)));
    s.push_str(&format!(
        "    \"single_ic_ols\": {},\n",
        fmt_ols(&p1.single_ic_ols)
    ));
    s.push_str(&format!("    \"rho_ols\": {}\n", fmt_ols(&p1.rho_ols)));
    s.push_str("  },\n");

    // Panel 1 by bit
    s.push_str("  \"panel1_by_bit\": [\n");
    for (i, r) in p1.by_bit.iter().enumerate() {
        let comma = if i + 1 < p1.by_bit.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"b\": {}, \"count\": {}, \"nfs_verified\": {}, \"single_ic_verified\": {}, \"rho_verified\": {}, \"nfs_mean_ops\": {:.2}, \"single_ic_mean_ops\": {:.2}, \"rho_mean_ops\": {:.2}, \"nfs_mean_wall_us\": {:.2}, \"single_ic_mean_wall_us\": {:.2}, \"rho_mean_wall_us\": {:.2}, \"ratio_rho_over_nfs_ops\": {:.4}, \"ratio_rho_over_nfs_wall\": {:.4}, \"mean_rat_bit_ratio\": {:.4}, \"mean_alg_bit_ratio\": {:.4}}}{}\n",
            r.b,
            r.count,
            r.nfs_verified,
            r.single_ic_verified,
            r.rho_verified,
            r.nfs_mean_ops,
            r.single_ic_mean_ops,
            r.rho_mean_ops,
            r.nfs_mean_wall_us,
            r.single_ic_mean_wall_us,
            r.rho_mean_wall_us,
            r.ratio_rho_over_nfs_ops,
            r.ratio_rho_over_nfs_wall,
            r.mean_rat_bit_ratio,
            r.mean_alg_bit_ratio,
            comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 1 instances
    s.push_str("  \"panel1_instances\": [\n");
    for (i, r) in p1.instances.iter().enumerate() {
        let comma = if i + 1 < p1.instances.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"b\": {}, \"p\": {}, \"ell\": {}, \"m\": {}, \"c1\": {}, \"c0\": {}, \"disc\": {}, \"f_splits_mod_ell\": {}, \"schirokauer_exact\": {}, \"nfs_verified\": {}, \"nfs_rels\": {}, \"nfs_sieve_ops\": {}, \"nfs_trial_ops\": {}, \"nfs_sch_ops\": {}, \"nfs_la_ops\": {}, \"nfs_descent_ops\": {}, \"nfs_total_ops\": {}, \"nfs_wall_us\": {:.2}, \"single_ic_ops\": {}, \"single_ic_wall_us\": {:.2}, \"rho_ops\": {}, \"rho_wall_us\": {:.2}}}{}\n",
            r.b,
            r.p,
            r.ell,
            r.m,
            r.c1,
            r.c0,
            r.disc,
            r.f_splits_mod_ell,
            r.schirokauer_pairs_exact,
            r.nfs.verified,
            r.nfs.relations_collected,
            r.nfs.sieve_ops,
            r.nfs.trial_ops,
            r.nfs.schirokauer_ops,
            r.nfs.la_ops,
            r.nfs.descent_ops,
            r.nfs.total_ops,
            r.nfs.wall_us,
            r.single_ic.ops,
            r.single_ic.wall_us,
            r.rho.ops,
            r.rho.wall_us,
            comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 summary
    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p2.total_curves));
    s.push_str(&format!("    \"total_gcd_eq_1\": {},\n", p2.total_gcd_eq_1));
    s.push_str(&format!(
        "    \"total_points_tested\": {},\n",
        p2.total_points_tested
    ));
    s.push_str(&format!(
        "    \"total_rr_verified\": {},\n",
        p2.total_rr_verified
    ));
    s.push_str(&format!(
        "    \"overall_mean_a_bit_ratio\": {:.6},\n",
        p2.overall_mean_a_bit_ratio
    ));
    s.push_str(&format!(
        "    \"overall_mean_b_bit_ratio\": {:.6},\n",
        p2.overall_mean_b_bit_ratio
    ));
    s.push_str(&format!(
        "    \"overall_mean_ne_bit_ratio\": {:.6},\n",
        p2.overall_mean_ne_bit_ratio
    ));
    s.push_str(&format!("    \"total_ec_smooth\": {},\n", p2.total_ec_smooth));
    s.push_str(&format!("    \"total_fp_smooth\": {},\n", p2.total_fp_smooth));
    s.push_str(&format!(
        "    \"pooled_smooth_parity_ratio\": {:.6},\n",
        p2.pooled_smooth_parity_ratio
    ));
    s.push_str(&format!(
        "    \"pooled_smooth_parity_z\": {:.6},\n",
        p2.pooled_smooth_parity_z
    ));
    s.push_str(&format!(
        "    \"total_ec_hom_relations\": {},\n",
        p2.total_ec_hom_relations
    ));
    s.push_str(&format!(
        "    \"pooled_s3_smooth_hits\": {},\n",
        p2.pooled_s3_smooth_hits
    ));
    s.push_str(&format!(
        "    \"pooled_s3_smooth_trials\": {},\n",
        p2.pooled_s3_smooth_trials
    ));
    s.push_str(&format!(
        "    \"pooled_s3_nonsmooth_hits\": {},\n",
        p2.pooled_s3_nonsmooth_hits
    ));
    s.push_str(&format!(
        "    \"pooled_s3_nonsmooth_trials\": {},\n",
        p2.pooled_s3_nonsmooth_trials
    ));
    s.push_str(&format!(
        "    \"pooled_s3_enrichment_ratio\": {:.6},\n",
        p2.pooled_s3_enrichment_ratio
    ));
    s.push_str(&format!(
        "    \"pooled_s3_enrichment_z\": {:.6},\n",
        p2.pooled_s3_enrichment_z
    ));
    s.push_str(&format!(
        "    \"max_abs_curve_s3_z\": {:.6},\n",
        p2.max_abs_curve_s3_z
    ));
    s.push_str(&format!(
        "    \"total_padic_checked\": {},\n",
        p2.total_padic_checked
    ));
    s.push_str(&format!(
        "    \"total_padic_kernel_hits\": {},\n",
        p2.total_padic_kernel_hits
    ));
    s.push_str(&format!(
        "    \"anomalous_curves\": {},\n",
        p2.anomalous_curves
    ));
    s.push_str(&format!(
        "    \"anomalous_pairs_tested\": {},\n",
        p2.anomalous_pairs_tested
    ));
    s.push_str(&format!(
        "    \"anomalous_pairs_exact\": {},\n",
        p2.anomalous_pairs_exact
    ));
    s.push_str(&format!(
        "    \"anomalous_dlp_targets\": {},\n",
        p2.anomalous_dlp_targets
    ));
    s.push_str(&format!(
        "    \"anomalous_dlp_verified\": {},\n",
        p2.anomalous_dlp_verified
    ));
    s.push_str(&format!(
        "    \"total_e2e_targets\": {},\n",
        p2.total_e2e_targets
    ));
    s.push_str(&format!(
        "    \"total_ec_rho_verified\": {},\n",
        p2.total_ec_rho_verified
    ));
    s.push_str(&format!(
        "    \"total_ec_s3_ic_verified\": {},\n",
        p2.total_ec_s3_ic_verified
    ));
    s.push_str(&format!(
        "    \"total_rho_wins_over_ic\": {},\n",
        p2.total_rho_wins_over_ic
    ));
    s.push_str(&format!(
        "    \"ec_rho_ols\": {},\n",
        fmt_ols(&p2.ec_rho_ols)
    ));
    s.push_str(&format!(
        "    \"ec_s3_ic_ols\": {}\n",
        fmt_ols(&p2.ec_s3_ic_ols)
    ));
    s.push_str("  },\n");

    // Panel 2 E2E by bit
    s.push_str("  \"panel2_e2e_by_bit\": [\n");
    for (i, r) in p2.e2e_by_bit.iter().enumerate() {
        let comma = if i + 1 < p2.e2e_by_bit.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"b\": {}, \"curves\": {}, \"targets\": {}, \"rho_verified\": {}, \"s3_ic_verified\": {}, \"rho_mean_ops\": {:.2}, \"s3_ic_mean_ops\": {:.2}, \"rho_mean_wall_us\": {:.2}, \"s3_ic_mean_wall_us\": {:.2}, \"ratio_ic_over_rho_ops\": {:.4}, \"ratio_ic_over_rho_wall\": {:.4}, \"rho_wins_count\": {}}}{}\n",
            r.b,
            r.curves,
            r.targets,
            r.rho_verified,
            r.s3_ic_verified,
            r.rho_mean_ops,
            r.s3_ic_mean_ops,
            r.rho_mean_wall_us,
            r.s3_ic_mean_wall_us,
            r.ratio_ic_over_rho_ops,
            r.ratio_ic_over_rho_wall,
            r.rho_wins_count,
            comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 curve audits
    s.push_str("  \"panel2_curve_audits\": [\n");
    for (i, c) in p2.curve_audits.iter().enumerate() {
        let comma = if i + 1 < p2.curve_audits.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\": {}, \"b\": {}, \"family\": \"{}\", \"p\": {}, \"order\": {}, \"gcd_n_p\": {}, \"smooth_bound\": {}, \"rr_verified\": {}, \"mean_a_bit_ratio\": {:.4}, \"mean_b_bit_ratio\": {:.4}, \"mean_ne_bit_ratio\": {:.4}, \"ec_smooth\": {}, \"fp_smooth\": {}, \"smooth_parity_ratio\": {:.4}, \"smooth_parity_z\": {:.4}, \"ec_hom_relations\": {}, \"s3_enrichment_ratio\": {:.4}, \"s3_enrichment_z\": {:.4}, \"padic_kernel_hits\": {}}}{}\n",
            c.idx,
            c.b,
            c.family,
            c.p,
            c.order,
            c.gcd_n_p,
            c.smooth_bound,
            c.rr_congruence_verified,
            c.mean_a_bit_ratio,
            c.mean_b_bit_ratio,
            c.mean_ne_bit_ratio,
            c.ec_smooth_count,
            c.fp_smooth_count,
            c.smooth_parity_ratio,
            c.smooth_parity_z,
            c.ec_hom_relations,
            c.s3_enrichment_ratio,
            c.s3_enrichment_z,
            c.padic_kernel_hits,
            comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 anomalous controls
    s.push_str("  \"panel2_anomalous_controls\": [\n");
    for (i, a) in p2.anomalous_controls.iter().enumerate() {
        let comma = if i + 1 < p2.anomalous_controls.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"b\": {}, \"p\": {}, \"pairs_tested\": {}, \"pairs_exact\": {}, \"dlp_targets\": {}, \"dlp_verified\": {}}}{}\n",
            a.b, a.p, a.pairs_tested, a.pairs_exact, a.dlp_targets, a.dlp_verified, comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(PathBuf::from(&args[i]));
            }
            "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }

    let seeds_path = seeds_path.expect("missing --seeds <path>");
    let out_path = out_path.expect("missing --out <path>");

    let t0 = Instant::now();
    let cfg = SeedConfig::load(&seeds_path).expect("failed to load SEEDS.json");
    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg);
    let wall_s = t0.elapsed().as_secs_f64();

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    let json = render_json(&p1, &p2, wall_s);
    fs::write(&out_path, json).expect("failed to write output JSON");

    println!(
        "Wave 78A complete in {:.3}s: P1 NFS {}/{} (alpha={:.4} vs rho={:.4}, 30b ops={:.2}x wall={:.2}x, sch={}/{}); P2 {} curves, {} pts (a_ratio={:.3}, b_ratio={:.3}, sm_parity={:.4} Z={:+.2}, hom_rels={}, s3_enrich={:.4} Z={:+.2}), anom {}/{}, E2E {}/{} (rho={:.4} vs s3_ic={:.4})",
        wall_s,
        p1.total_nfs_verified,
        p1.total_instances,
        p1.nfs_ols.slope,
        p1.rho_ols.slope,
        p1.by_bit.last().map(|r| r.ratio_rho_over_nfs_ops).unwrap_or(0.0),
        p1.by_bit.last().map(|r| r.ratio_rho_over_nfs_wall).unwrap_or(0.0),
        p1.total_schirokauer_exact,
        p1.total_schirokauer_pairs,
        p2.total_curves,
        p2.total_points_tested,
        p2.overall_mean_a_bit_ratio,
        p2.overall_mean_b_bit_ratio,
        p2.pooled_smooth_parity_ratio,
        p2.pooled_smooth_parity_z,
        p2.total_ec_hom_relations,
        p2.pooled_s3_enrichment_ratio,
        p2.pooled_s3_enrichment_z,
        p2.anomalous_dlp_verified,
        p2.anomalous_dlp_targets,
        p2.total_ec_s3_ic_verified,
        p2.total_e2e_targets,
        p2.ec_rho_ols.slope,
        p2.ec_s3_ic_ols.slope,
    );
}

#[cfg(test)]
mod tests {
    use crate::ec::smart_padic_log;
    use crate::math::{add_mod, gcd_u64, isqrt_u64, mul_mod, pow_mod, rational_reconstruct};
    use crate::panel1_nfs::{
        find_subgroup_generator, generate_safe_primes, schirokauer_map_elem, select_base_m_poly,
        solve_fp_nfs, solve_fp_rho_w16, QuadModL2,
    };
    use crate::panel2_ec::{
        generate_anomalous_curve, generate_prime_order_curve, solve_ec_rho_w16_neg,
        solve_ec_s3_m2_ic,
    };
    use crate::prng::SplitMix64;

    #[test]
    fn test_rational_reconstruct_exact() {
        let p = 1_000_003u64;
        let bound = isqrt_u64(p) as i64;
        let mut rng = SplitMix64::new(42);
        for _ in 0..500 {
            let x = rng.next_inclusive(1, p - 1);
            let (a, b, _) = rational_reconstruct(x, p);
            assert!(b > 0 && b <= bound);
            assert!(a.abs() <= bound);
            assert_eq!(gcd_u64(a.unsigned_abs(), b as u64), 1);
            assert_eq!(
                ((a as i128) - (b as i128) * (x as i128)).rem_euclid(p as i128),
                0
            );
        }
    }

    #[test]
    fn test_quadratic_nfs_and_schirokauer_exact() {
        let mut rng = SplitMix64::new(12345);
        let primes = generate_safe_primes(20, 2, &mut rng);
        for (p, ell) in primes {
            let poly = select_base_m_poly(p, ell);
            let fm = (poly.m as i128).pow(2)
                + (poly.c1 as i128) * (poly.m as i128)
                + (poly.c0 as i128);
            assert_eq!(fm.rem_euclid(p as i128), 0);
            assert!(poly.disc > 0);
            // Schirokauer additivity check
            let l2 = (ell as u128) * (ell as u128);
            let neg_c0 = (-(poly.c0 as i128)).rem_euclid(l2 as i128) as u128;
            let neg_c1 = (-(poly.c1 as i128)).rem_euclid(l2 as i128) as u128;
            for _ in 0..16 {
                let u = QuadModL2::from_pair(17, 3, l2);
                let v = QuadModL2::from_pair(23, 5, l2);
                let uv = u.mul(v, neg_c0, neg_c1, l2);
                let ((lu0, lu1), _) = schirokauer_map_elem(u, &poly).unwrap();
                let ((lv0, lv1), _) = schirokauer_map_elem(v, &poly).unwrap();
                let ((luv0, luv1), _) = schirokauer_map_elem(uv, &poly).unwrap();
                assert_eq!(luv0, add_mod(lu0, lv0, ell));
                assert_eq!(luv1, add_mod(lu1, lv1, ell));
            }
            let g = find_subgroup_generator(p, ell);
            let k = rng.next_inclusive(2, ell - 2);
            let h = pow_mod(g, k, p);
            let res = solve_fp_nfs(20, p, ell, g, h, &poly, &mut rng, true);
            assert!(res.verified);
            assert_eq!(res.k_rec, k);
            let rho = solve_fp_rho_w16(p, ell, g, h, 16, 16, &mut rng);
            assert!(rho.verified);
            assert_eq!(rho.k_rec, k);
        }
    }

    #[test]
    fn test_ec_ordinary_vs_anomalous_smart_and_e2e() {
        let mut rng = SplitMix64::new(98765);
        let curve = generate_prime_order_curve(14, false, &mut rng);
        assert_eq!(gcd_u64(curve.order, curve.p), 1);
        assert!(smart_padic_log(&curve, curve.gen).is_none());

        let k = rng.next_inclusive(2, curve.order - 2);
        let q = curve.mul(k, curve.gen);
        let (kr, ok_r, _, _) = solve_ec_rho_w16_neg(&curve, q, 16, 16, &mut rng);
        assert!(ok_r && kr == k);
        let (ki, ok_i, _, _, _) = solve_ec_s3_m2_ic(&curve, q, &mut rng);
        assert!(ok_i && ki == k);

        // Anomalous control
        let anom = generate_anomalous_curve(13, &mut rng);
        assert_eq!(anom.order, anom.p);
        let lg = smart_padic_log(&anom, anom.gen).unwrap();
        let p1 = anom.mul(19, anom.gen);
        let p2 = anom.mul(37, anom.gen);
        let p12 = anom.add(p1, p2);
        let l1 = smart_padic_log(&anom, p1).unwrap();
        let l2 = smart_padic_log(&anom, p2).unwrap();
        let l12 = smart_padic_log(&anom, p12).unwrap();
        assert_eq!(l12, add_mod(l1, l2, anom.p));
        let inv_lg = crate::math::inv_mod(lg, anom.p).unwrap();
        assert_eq!(mul_mod(l1, inv_lg, anom.p), 19);
    }
}
