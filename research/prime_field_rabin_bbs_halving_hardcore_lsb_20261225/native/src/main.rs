#![forbid(unsafe_code)]

mod arith;
mod ec;
mod panels;
mod prng;

use std::collections::BTreeMap;
use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::time::Instant;

use panels::{run_panel1, run_panel2, run_panel3_and_4, Panel1Output, Panel2Output, Panel3And4Output};
use prng::{parse_seed_streams, OlsFit};

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"ci95_lo\": {:.6}, \"ci95_hi\": {:.6}, \"r2\": {:.6}, \"n\": {}}}",
        o.slope, o.intercept, o.slope_ci95_lo, o.slope_ci95_hi, o.r2, o.n
    )
}

fn render_json(p1: &Panel1Output, p2: &Panel2Output, p34: &Panel3And4Output, wall_s: f64) -> String {
    let mut s = String::with_capacity(65536);
    writeln!(s, "{{").unwrap();
    writeln!(
        s,
        "  \"study_id\": \"PRIME-RABIN-BBS-POINT-HALVING-HARDCORE-LSB-REDUCTION-EC-20261225\","
    )
    .unwrap();
    writeln!(s, "  \"experiment_id\": \"EXP-PRAB-001\",").unwrap();
    writeln!(s, "  \"wall_s\": {:.6},", wall_s).unwrap();

    // Panel 1 summary
    writeln!(s, "  \"panel1_summary\": {{").unwrap();
    writeln!(s, "    \"total_moduli\": {},", p1.total_moduli).unwrap();
    writeln!(s, "    \"moduli_factored\": {},", p1.moduli_factored).unwrap();
    writeln!(s, "    \"total_rabin_trials\": {},", p1.total_rabin_trials).unwrap();
    writeln!(s, "    \"rabin_trials_verified\": {},", p1.rabin_trials_verified).unwrap();
    writeln!(
        s,
        "    \"rabin_overall_mean_queries\": {:.6},",
        p1.rabin_overall_mean_queries
    )
    .unwrap();
    writeln!(s, "    \"rabin_query_ols\": {},", fmt_ols(&p1.rabin_query_ols)).unwrap();
    writeln!(s, "    \"total_bbs_moduli\": {},", p1.total_bbs_moduli).unwrap();
    writeln!(s, "    \"bbs_moduli_exact\": {},", p1.bbs_moduli_exact).unwrap();
    writeln!(s, "    \"total_bbs_steps\": {},", p1.total_bbs_steps).unwrap();
    writeln!(s, "    \"bbs_steps_exact\": {}", p1.bbs_steps_exact).unwrap();
    writeln!(s, "  }},").unwrap();

    // Panel 1 rows
    writeln!(s, "  \"panel1_moduli\": [").unwrap();
    for (i, r) in p1.rows.iter().enumerate() {
        let comma = if i + 1 < p1.rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"index\": {}, \"bits\": {}, \"modulus\": {}, \"p\": {}, \"q\": {}, \"rabin_trials\": {}, \"rabin_factored\": {}, \"rabin_mean_queries\": {:.6}, \"bbs_steps\": {}, \"bbs_exact_steps\": {}, \"bbs_full_reversal\": {}}}{}",
            r.index,
            r.bits,
            r.modulus,
            r.p,
            r.q,
            r.rabin_trials,
            r.rabin_factored,
            r.rabin_mean_queries,
            r.bbs_steps,
            r.bbs_exact_steps,
            r.bbs_full_reversal,
            comma
        )
        .unwrap();
    }
    writeln!(s, "  ],").unwrap();

    // Panel 2 summary
    writeln!(s, "  \"panel2_summary\": {{").unwrap();
    writeln!(s, "    \"total_curves\": {},", p2.total_curves).unwrap();
    writeln!(s, "    \"exact_halvings_ok\": {},", p2.exact_halvings_ok).unwrap();
    writeln!(s, "    \"exact_halvings_total\": {},", p2.exact_halvings_total).unwrap();
    writeln!(s, "    \"quartic_unique_ok\": {},", p2.quartic_unique_ok).unwrap();
    writeln!(s, "    \"quartic_total\": {},", p2.quartic_total).unwrap();
    writeln!(s, "    \"full2t_curves\": {},", p2.full2t_curves).unwrap();
    writeln!(s, "    \"full2t_points_total\": {},", p2.full2t_points_total).unwrap();
    writeln!(s, "    \"full2t_deg4_exact\": {},", p2.full2t_deg4_exact).unwrap();
    writeln!(s, "    \"exact_lsb_solved\": {},", p2.exact_lsb_solved).unwrap();
    writeln!(s, "    \"exact_lsb_total\": {},", p2.exact_lsb_total).unwrap();
    writeln!(
        s,
        "    \"exact_lsb_halvings_ols\": {},",
        fmt_ols(&p2.exact_lsb_halvings_ols)
    )
    .unwrap();
    writeln!(
        s,
        "    \"exact_lsb_ec_ops_ols\": {},",
        fmt_ols(&p2.exact_lsb_ec_ops_ols)
    )
    .unwrap();
    writeln!(s, "    \"noisy_lsb_solved\": {},", p2.noisy_lsb_solved).unwrap();
    writeln!(s, "    \"noisy_lsb_total\": {},", p2.noisy_lsb_total).unwrap();
    writeln!(
        s,
        "    \"noisy_lsb_halvings_ols\": {},",
        fmt_ols(&p2.noisy_lsb_halvings_ols)
    )
    .unwrap();
    writeln!(
        s,
        "    \"noisy_lsb_queries_ols\": {},",
        fmt_ols(&p2.noisy_lsb_queries_ols)
    )
    .unwrap();
    writeln!(s, "    \"matched_rho_solved\": {},", p2.matched_rho_solved).unwrap();
    writeln!(s, "    \"matched_rho_total\": {},", p2.matched_rho_total).unwrap();
    writeln!(
        s,
        "    \"matched_rho_steps_ols\": {},",
        fmt_ols(&p2.matched_rho_steps_ols)
    )
    .unwrap();
    writeln!(
        s,
        "    \"matched_rho_ec_ops_ols\": {},",
        fmt_ols(&p2.matched_rho_ec_ops_ols)
    )
    .unwrap();
    writeln!(
        s,
        "    \"speedup_22b_steps_vs_rho\": {:.6},",
        p2.speedup_22b_steps_vs_rho
    )
    .unwrap();
    writeln!(
        s,
        "    \"speedup_22b_ec_ops_vs_rho\": {:.6}",
        p2.speedup_22b_ec_ops_vs_rho
    )
    .unwrap();
    writeln!(s, "  }},").unwrap();

    // Panel 2 curves
    writeln!(s, "  \"panel2_curves\": [").unwrap();
    for (i, r) in p2.curve_rows.iter().enumerate() {
        let comma = if i + 1 < p2.curve_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"index\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"exact_halvings_ok\": {}, \"exact_halvings_total\": {}, \"quartic_unique_ok\": {}, \"quartic_total\": {}, \"exact_lsb_solved\": {}, \"exact_lsb_mean_halvings\": {:.4}, \"exact_lsb_mean_ec_ops\": {:.4}, \"noisy_lsb_solved\": {}, \"noisy_lsb_mean_halvings\": {:.4}, \"noisy_lsb_mean_queries\": {:.4}, \"noisy_lsb_mean_ec_ops\": {:.4}, \"rho_solved\": {}, \"rho_mean_steps\": {:.4}, \"rho_mean_ec_ops\": {:.4}}}{}",
            r.index,
            r.bits,
            r.p,
            r.a,
            r.b,
            r.order,
            r.exact_halvings_ok,
            r.exact_halvings_total,
            r.quartic_unique_ok,
            r.quartic_total,
            r.exact_lsb_solved,
            r.exact_lsb_mean_halvings,
            r.exact_lsb_mean_ec_ops,
            r.noisy_lsb_solved,
            r.noisy_lsb_mean_halvings,
            r.noisy_lsb_mean_queries,
            r.noisy_lsb_mean_ec_ops,
            r.rho_solved,
            r.rho_mean_steps,
            r.rho_mean_ec_ops,
            comma
        )
        .unwrap();
    }
    writeln!(s, "  ],").unwrap();

    // Panel 3 summary
    writeln!(s, "  \"panel3_summary\": {{").unwrap();
    writeln!(s, "    \"total_curves\": {},", p34.total_curves).unwrap();
    writeln!(s, "    \"total_targets\": {},", p34.total_targets).unwrap();
    writeln!(s, "    \"orbit_checks_ok\": {},", p34.orbit_checks_ok).unwrap();
    writeln!(s, "    \"orbit_checks_total\": {},", p34.orbit_checks_total).unwrap();
    writeln!(s, "    \"quartic_deg1_ok\": {},", p34.quartic_deg1_ok).unwrap();
    writeln!(
        s,
        "    \"quartic_root_match_ok\": {},",
        p34.quartic_root_match_ok
    )
    .unwrap();
    writeln!(s, "    \"cubic_disc_qr_ok\": {},", p34.cubic_disc_qr_ok).unwrap();
    writeln!(
        s,
        "    \"total_leaking_curves_any\": {},",
        p34.total_leaking_curves_any
    )
    .unwrap();
    writeln!(s, "    \"plugin_targets_total\": {},", p34.plugin_targets_total).unwrap();
    writeln!(
        s,
        "    \"plugin_coord_solved_targets\": {},",
        p34.plugin_coord_solved_targets
    )
    .unwrap();
    writeln!(
        s,
        "    \"plugin_coord_solved_curves\": {},",
        p34.plugin_coord_solved_curves
    )
    .unwrap();
    writeln!(
        s,
        "    \"plugin_disc_solved_targets\": {},",
        p34.plugin_disc_solved_targets
    )
    .unwrap();
    writeln!(
        s,
        "    \"plugin_disc_solved_curves\": {},",
        p34.plugin_disc_solved_curves
    )
    .unwrap();
    writeln!(s, "    \"predictors\": [").unwrap();
    for (i, pr) in p34.predictors.iter().enumerate() {
        let comma = if i + 1 < p34.predictors.len() { "," } else { "" };
        writeln!(
            s,
            "      {{\"name\": \"{}\", \"total_targets\": {}, \"accuracy\": {:.6}, \"auc\": {:.6}, \"mean_mi_bc_bits\": {:.6}, \"max_abs_z\": {:.6}, \"leaking_curves_z4\": {}}}{}",
            pr.name,
            pr.total_targets,
            pr.accuracy,
            pr.auc,
            pr.mean_mi_bc_bits,
            pr.max_abs_z,
            pr.leaking_curves_z4,
            comma
        )
        .unwrap();
    }
    writeln!(s, "    ]").unwrap();
    writeln!(s, "  }},").unwrap();

    // Panel 3 curves
    writeln!(s, "  \"panel3_curves\": [").unwrap();
    for (i, r) in p34.curve_rows.iter().enumerate() {
        let comma = if i + 1 < p34.curve_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"index\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"orbit_checks_ok\": {}, \"orbit_checks_total\": {}, \"quartic_deg1_ok\": {}, \"quartic_root_match_ok\": {}, \"cubic_disc_qr_ok\": {}, \"x_parity_auc\": {:.6}, \"y_parity_auc\": {:.6}, \"x_legendre_auc\": {:.6}, \"half_x_parity_auc\": {:.6}, \"disc_parity_auc\": {:.6}, \"plugin_coord_solved\": {}, \"plugin_disc_solved\": {}, \"rho_solved\": {}, \"rho_mean_steps\": {:.4}, \"rho_mean_ec_ops\": {:.4}}}{}",
            r.index,
            r.bits,
            r.p,
            r.order,
            r.orbit_checks_ok,
            r.orbit_checks_total,
            r.quartic_deg1_ok,
            r.quartic_root_match_ok,
            r.cubic_disc_qr_ok,
            r.x_parity_auc,
            r.y_parity_auc,
            r.x_legendre_auc,
            r.half_x_parity_auc,
            r.disc_parity_auc,
            r.plugin_coord_solved,
            r.plugin_disc_solved,
            r.rho_solved,
            r.rho_mean_steps,
            r.rho_mean_ec_ops,
            comma
        )
        .unwrap();
    }
    writeln!(s, "  ],").unwrap();

    // Panel 4 consolidated benchmarks
    writeln!(s, "  \"panel4_benchmarks\": {{").unwrap();
    writeln!(s, "    \"cold_rho_solved\": {},", p34.cold_rho_solved).unwrap();
    writeln!(s, "    \"cold_rho_total\": {},", p34.cold_rho_total).unwrap();
    writeln!(
        s,
        "    \"cold_rho_steps_ols\": {},",
        fmt_ols(&p34.cold_rho_steps_ols)
    )
    .unwrap();
    writeln!(
        s,
        "    \"cold_rho_ec_ops_ols\": {},",
        fmt_ols(&p34.cold_rho_ec_ops_ols)
    )
    .unwrap();
    writeln!(s, "    \"cold_rho_ram_bytes\": {},", p34.cold_rho_ram_bytes).unwrap();
    writeln!(s, "    \"methods\": [").unwrap();
    writeln!(
        s,
        "      {{\"name\": \"rabin_sqrt_oracle_factoring_o1\", \"regime\": \"positive_control_a_blum_24b_56b\", \"solved\": {}, \"total\": {}, \"ols_slope\": {:.6}, \"metric\": \"log2(queries)_vs_log2(M)\", \"mean_work\": {:.4}}},",
        p1.moduli_factored,
        p1.total_moduli,
        p1.rabin_query_ols.slope,
        p1.rabin_overall_mean_queries
    )
    .unwrap();
    writeln!(
        s,
        "      {{\"name\": \"ec_lsb_oracle_halving_ologn2\", \"regime\": \"positive_control_b_ec_12b_22b\", \"solved_exact\": {}, \"solved_noisy80\": {}, \"total\": {}, \"ols_slope_halvings\": {:.6}, \"ols_slope_ec_ops\": {:.6}, \"ols_slope_noisy80_halvings\": {:.6}, \"speedup_22b_steps_vs_rho\": {:.4}}},",
        p2.exact_lsb_solved,
        p2.noisy_lsb_solved,
        p2.exact_lsb_total,
        p2.exact_lsb_halvings_ols.slope,
        p2.exact_lsb_ec_ops_ols.slope,
        p2.noisy_lsb_halvings_ols.slope,
        p2.speedup_22b_steps_vs_rho
    )
    .unwrap();
    writeln!(
        s,
        "      {{\"name\": \"cold_ec_pollard_rho_w16_neg\", \"regime\": \"cold_ec_12b_18b\", \"solved\": {}, \"total\": {}, \"ols_slope_steps\": {:.6}, \"ols_slope_ec_ops\": {:.6}, \"ram_bytes\": {}}},",
        p34.cold_rho_solved,
        p34.cold_rho_total,
        p34.cold_rho_steps_ols.slope,
        p34.cold_rho_ec_ops_ols.slope,
        p34.cold_rho_ram_bytes
    )
    .unwrap();
    writeln!(
        s,
        "      {{\"name\": \"cold_ec_coord_lsb_halving_probe\", \"regime\": \"cold_ec_12b_18b\", \"solved_curves\": {}, \"total_curves\": {}, \"solved_targets\": {}, \"total_targets\": {}}},",
        p34.plugin_coord_solved_curves,
        p34.total_curves,
        p34.plugin_coord_solved_targets,
        p34.plugin_targets_total
    )
    .unwrap();
    writeln!(
        s,
        "      {{\"name\": \"cold_ec_quartic_halving_disc_probe\", \"regime\": \"cold_ec_12b_18b\", \"solved_curves\": {}, \"total_curves\": {}, \"solved_targets\": {}, \"total_targets\": {}}}",
        p34.plugin_disc_solved_curves,
        p34.total_curves,
        p34.plugin_disc_solved_targets,
        p34.plugin_targets_total
    )
    .unwrap();
    writeln!(s, "    ]").unwrap();
    writeln!(s, "  }}").unwrap();
    writeln!(s, "}}").unwrap();
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = Some(args[i + 1].clone());
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = Some(args[i + 1].clone());
                i += 2;
            }
            _ => {
                i += 1;
            }
        }
    }

    let streams: BTreeMap<String, u64> = if let Some(sp) = &seeds_path {
        let text = fs::read_to_string(sp).expect("failed to read SEEDS.json");
        parse_seed_streams(&text)
    } else {
        BTreeMap::new()
    };

    let t0 = Instant::now();
    let p1 = run_panel1(&streams);
    let p2 = run_panel2(&streams);
    let p34 = run_panel3_and_4(&streams);
    let wall_s = t0.elapsed().as_secs_f64();

    let json = render_json(&p1, &p2, &p34, wall_s);
    if let Some(op) = &out_path {
        if let Some(parent) = Path::new(op).parent() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
        fs::write(op, &json).expect("failed to write results.json");
    } else {
        print!("{}", json);
    }

    eprintln!(
        "Wave 97D complete in {:.3}s: P1 Rabin {}/{} (mean_q={:.2}, OLS={:.3}) & BBS {}/{}; P2 exact_halve {}/{}, quartic {}/{} (full2t deg4 {}/{}), LSB exact {}/{} & noisy80 {}/{} (22b speedup {:.1}x vs rho {}/{}); P3 orbit {}/{}, deg1 {}/{}, leaks {}/{}, cold_plugin coord={}/{} disc={}/{}; P4 cold_rho {}/{} (OLS={:.3})",
        wall_s,
        p1.moduli_factored,
        p1.total_moduli,
        p1.rabin_overall_mean_queries,
        p1.rabin_query_ols.slope,
        p1.bbs_steps_exact,
        p1.total_bbs_steps,
        p2.exact_halvings_ok,
        p2.exact_halvings_total,
        p2.quartic_unique_ok,
        p2.quartic_total,
        p2.full2t_deg4_exact,
        p2.full2t_points_total,
        p2.exact_lsb_solved,
        p2.exact_lsb_total,
        p2.noisy_lsb_solved,
        p2.noisy_lsb_total,
        p2.speedup_22b_steps_vs_rho,
        p2.matched_rho_solved,
        p2.matched_rho_total,
        p34.orbit_checks_ok,
        p34.orbit_checks_total,
        p34.quartic_deg1_ok,
        p34.total_targets,
        p34.total_leaking_curves_any,
        p34.total_curves,
        p34.plugin_coord_solved_curves,
        p34.total_curves,
        p34.plugin_disc_solved_curves,
        p34.total_curves,
        p34.cold_rho_solved,
        p34.cold_rho_total,
        p34.cold_rho_steps_ols.slope
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use arith::{gcd_u64, is_prime_u64, legendre_symbol, mul_mod, poly_eval, random_blum_modulus, sqrt_mod_p};
    use ec::{generate_full_2_torsion_curve, generate_prime_order_curve, pollard_rho_w16_neg, Point};
    use panels::{
        bbs_principal_sqrt, lsb_halving_reduction_exact, lsb_halving_reduction_noisy80,
        rabin_blind_sqrt_oracle,
    };
    use prng::SplitMix64;

    #[test]
    fn test_rabin_factoring_and_bbs_reversal() {
        let mut rng = SplitMix64::new(42);
        for bits in [24, 32, 40, 48] {
            let (m, p, q) = random_blum_modulus(&mut rng, bits);
            assert_eq!(p % 4, 3);
            assert_eq!(q % 4, 3);
            assert_eq!((p as u128) * (q as u128), m as u128);
            // Rabin factoring
            let mut factored = false;
            for _ in 0..64 {
                let x = rng.gen_range_inclusive(2, m - 2);
                if gcd_u64(x, m) != 1 {
                    continue;
                }
                let y = mul_mod(x, x, m);
                let r = rabin_blind_sqrt_oracle(y, p, q, &mut rng);
                assert_eq!(mul_mod(r, r, m), y);
                let g = gcd_u64(x.abs_diff(r), m);
                if g > 1 && g < m {
                    assert!(is_prime_u64(g) && is_prime_u64(m / g));
                    factored = true;
                    break;
                }
            }
            assert!(factored);
            // BBS 10-step backwards reversal
            let mut s = rng.gen_range_inclusive(2, m - 2);
            while gcd_u64(s, m) != 1 {
                s += 1;
            }
            let x0 = mul_mod(s, s, m);
            let mut st = vec![x0];
            for _ in 0..10 {
                let nxt = mul_mod(*st.last().unwrap(), *st.last().unwrap(), m);
                st.push(nxt);
            }
            let mut cur = *st.last().unwrap();
            for i in (0..10).rev() {
                cur = bbs_principal_sqrt(cur, p, q);
                assert_eq!(cur, st[i]);
            }
        }
    }

    #[test]
    fn test_exact_and_quartic_halving_vs_full2t() {
        let mut rng = SplitMix64::new(1337);
        let curve = generate_prime_order_curve(&mut rng, 14);
        for _ in 0..32 {
            let k = rng.gen_range_inclusive(1, curve.order - 1);
            let q = curve.scalar_mul(k, curve.generator);
            let h = curve.halve(q);
            assert_eq!(curve.double(h), q);
            let qr = curve.quartic_halve_n_free(q, &mut rng);
            assert_eq!(qr.rational_deg, 1);
            assert_eq!(qr.roots.len(), 1);
            assert_eq!(qr.half_point, Some(h));
            if let Point::Affine(xq, _) = q {
                let f = curve.quartic_halving_poly(xq);
                assert_eq!(poly_eval(&f, qr.roots[0], curve.p), 0);
            }
            let (c0, c1, c2) = qr.cubic_cofactor.unwrap();
            let disc = arith::cubic_discriminant(c0, c1, c2, curve.p);
            assert_eq!(legendre_symbol(disc, curve.p), 1);
        }

        // Full 2-torsion curve must yield 4 rational roots for doubled points
        let c2t = generate_full_2_torsion_curve(&mut rng, 14);
        let mut checked = 0;
        while checked < 16 {
            let pt = c2t.random_point(&mut rng);
            let q = c2t.double(pt);
            if let Point::Affine(_, yq) = q {
                if yq == 0 {
                    continue;
                }
                let qr = c2t.quartic_halve_n_free(q, &mut rng);
                assert_eq!(qr.rational_deg, 4);
                assert_eq!(qr.roots.len(), 4);
                checked += 1;
            }
        }
    }

    #[test]
    fn test_lsb_halving_exact_noisy_and_rho() {
        let mut rng = SplitMix64::new(9001);
        let curve = generate_prime_order_curve(&mut rng, 14);
        for t in 0..8 {
            let k = rng.gen_range_inclusive(1, curve.order - 1);
            let q = curve.scalar_mul(k, curve.generator);
            let (k_ex, halvings, _) = lsb_halving_reduction_exact(&curve, q, k);
            assert_eq!(k_ex, k);
            assert_eq!(halvings, (64 - curve.order.leading_zeros()) as u64);

            let (k_no, _, _, _) =
                lsb_halving_reduction_noisy80(&curve, t, q, k, 75, 0x1234 + t as u64, &mut rng);
            assert_eq!(k_no, k);

            let (k_rho, _, _) = pollard_rho_w16_neg(&curve, q, &mut rng).expect("rho must solve");
            assert_eq!(k_rho, k);
            assert_eq!(curve.scalar_mul(k_rho, curve.generator), q);
        }
    }

    #[test]
    fn test_tonelli_shanks_all_mods() {
        for &p in &[17u64, 97, 257, 1009, 65537] {
            for x in 1..20u64 {
                let sq = mul_mod(x, x, p);
                let r = sqrt_mod_p(sq, p).unwrap();
                assert_eq!(mul_mod(r, r, p), sq);
            }
        }
    }
}
