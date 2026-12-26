#![forbid(unsafe_code)]

mod arith;
mod ec;
mod ec_solvers;
mod fpstar_solvers;
mod panels;
mod prng;

use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

use panels::{build_group_registry, run_panel1, run_panel2, run_panel3, Panel1Report, Panel2Report, Panel3Report};
use prng::load_seeds_config;

fn opt_f64(v: Option<f64>) -> String {
    match v {
        Some(x) => format!("{x:.6}"),
        None => "null".to_string(),
    }
}

fn render_results_json(
    p1: &Panel1Report,
    p2: &Panel2Report,
    p3: &Panel3Report,
    wall_s: f64,
) -> String {
    let mut s = String::with_capacity(64 * 1024);
    let _ = writeln!(s, "{{");
    let _ = writeln!(
        s,
        "  \"study_id\": \"PRIME-DICKMAN-SMOOTHNESS-FPSTAR-VS-EC-LIFT-20261225\","
    );
    let _ = writeln!(s, "  \"wall_s\": {wall_s:.4},");

    // Panel 1 summary
    let _ = writeln!(s, "  \"panel1_summary\": {{");
    let _ = writeln!(s, "    \"total_targets\": {},", p1.total_targets);
    let _ = writeln!(s, "    \"direct_verified\": {},", p1.direct_verified);
    let _ = writeln!(s, "    \"ratrec_verified\": {},", p1.ratrec_verified);
    let _ = writeln!(s, "    \"rho_verified\": {},", p1.rho_verified);
    let _ = writeln!(s, "    \"direct_ols_slope\": {:.6},", p1.direct_ols_slope);
    let _ = writeln!(s, "    \"direct_ols_se\": {:.6},", p1.direct_ols_se);
    let _ = writeln!(s, "    \"ratrec_ols_slope\": {:.6},", p1.ratrec_ols_slope);
    let _ = writeln!(s, "    \"ratrec_ols_se\": {:.6},", p1.ratrec_ols_se);
    let _ = writeln!(
        s,
        "    \"ratrec_late_slope_26_34\": {:.6},",
        p1.ratrec_late_slope_26_34
    );
    let _ = writeln!(s, "    \"rho_ols_slope\": {:.6},", p1.rho_ols_slope);
    let _ = writeln!(s, "    \"rho_ols_se\": {:.6},", p1.rho_ols_se);
    let _ = writeln!(
        s,
        "    \"speedup_30b_direct\": {:.6},",
        p1.speedup_30b_direct
    );
    let _ = writeln!(
        s,
        "    \"speedup_34b_direct\": {:.6},",
        p1.speedup_34b_direct
    );
    let _ = writeln!(
        s,
        "    \"speedup_30b_ratrec\": {:.6},",
        p1.speedup_30b_ratrec
    );
    let _ = writeln!(
        s,
        "    \"speedup_34b_ratrec\": {:.6},",
        p1.speedup_34b_ratrec
    );
    let _ = writeln!(
        s,
        "    \"speedup_34b_ratrec_wall\": {:.6}",
        p1.speedup_34b_ratrec_wall
    );
    let _ = writeln!(s, "  }},");

    // Panel 1 rows
    let _ = writeln!(s, "  \"panel1_rows\": [");
    for (i, r) in p1.rows.iter().enumerate() {
        let comma = if i + 1 < p1.rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"bits\": {}, \"p\": {}, \"q\": {}, \"targets\": {}, \"direct_verified\": {}, \"ratrec_verified\": {}, \"rho_verified\": {}, \"direct_fb_size\": {}, \"ratrec_fb_size\": {}, \"direct_mean_ops\": {:.4}, \"direct_mean_ops30\": {:.4}, \"direct_mean_wall_us\": {:.4}, \"ratrec_mean_ops\": {:.4}, \"ratrec_mean_ops30\": {:.4}, \"ratrec_mean_wall_us\": {:.4}, \"rho_mean_ops\": {:.4}, \"rho_mean_ops30\": {:.4}, \"rho_mean_wall_us\": {:.4}, \"speedup_direct_vs_rho_ops\": {:.6}, \"speedup_ratrec_vs_rho_ops\": {:.6}, \"speedup_ratrec_vs_rho_wall\": {:.6}}}{comma}",
            r.bits,
            r.p,
            r.q,
            r.targets,
            r.direct_verified,
            r.ratrec_verified,
            r.rho_verified,
            r.direct_fb_size,
            r.ratrec_fb_size,
            r.direct_mean_ops,
            r.direct_mean_ops30,
            r.direct_mean_wall_us,
            r.ratrec_mean_ops,
            r.ratrec_mean_ops30,
            r.ratrec_mean_wall_us,
            r.rho_mean_ops,
            r.rho_mean_ops30,
            r.rho_mean_wall_us,
            r.speedup_direct_vs_rho_ops,
            r.speedup_ratrec_vs_rho_ops,
            r.speedup_ratrec_vs_rho_wall
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 2 summary
    let _ = writeln!(s, "  \"panel2_summary\": {{");
    let _ = writeln!(s, "    \"total_hom_triples\": {},", p2.total_hom_triples);
    let _ = writeln!(
        s,
        "    \"total_fpstar_hom_hits\": {},",
        p2.total_fpstar_hom_hits
    );
    let _ = writeln!(s, "    \"total_ec_mul_hits\": {},", p2.total_ec_mul_hits);
    let _ = writeln!(s, "    \"total_ec_add_hits\": {},", p2.total_ec_add_hits);
    let _ = writeln!(
        s,
        "    \"ec_mul_hom_rate\": {:.8},",
        (p2.total_ec_mul_hits as f64) / (p2.total_hom_triples as f64)
    );
    let _ = writeln!(
        s,
        "    \"ec_add_hom_rate\": {:.8},",
        (p2.total_ec_add_hits as f64) / (p2.total_hom_triples as f64)
    );
    let _ = writeln!(
        s,
        "    \"max_abs_z_coord_vs_fpstar\": {:.6},",
        p2.max_abs_z_coord_vs_fpstar
    );
    let _ = writeln!(
        s,
        "    \"mean_ratio_coord_vs_fpstar\": {:.6},",
        p2.mean_ratio_coord_vs_fpstar
    );
    let _ = writeln!(s, "    \"fpstar_slope_u2\": {:.6},", p2.fpstar_slope_u2);
    let _ = writeln!(s, "    \"fpstar_slope_u3\": {:.6},", p2.fpstar_slope_u3);
    let _ = writeln!(s, "    \"fpstar_slope_u4\": {:.6},", p2.fpstar_slope_u4);
    let _ = writeln!(s, "    \"ec_coord_slope_u2\": {:.6},", p2.ec_coord_slope_u2);
    let _ = writeln!(s, "    \"ec_coord_slope_u3\": {:.6},", p2.ec_coord_slope_u3);
    let _ = writeln!(s, "    \"ec_coord_slope_u4\": {:.6},", p2.ec_coord_slope_u4);
    let _ = writeln!(
        s,
        "    \"ec_m2_exist_slope_u3\": {:.6},",
        p2.ec_m2_exist_slope_u3
    );
    let _ = writeln!(
        s,
        "    \"ec_m2_exist_slope_u4\": {:.6},",
        p2.ec_m2_exist_slope_u4
    );
    let _ = writeln!(
        s,
        "    \"ec_m2_pair_slope_u2\": {:.6},",
        p2.ec_m2_pair_slope_u2
    );
    let _ = writeln!(
        s,
        "    \"ec_m2_pair_slope_u3\": {:.6},",
        p2.ec_m2_pair_slope_u3
    );
    let _ = writeln!(
        s,
        "    \"ec_m2_pair_slope_u4\": {:.6},",
        p2.ec_m2_pair_slope_u4
    );
    let _ = writeln!(s, "    \"ec_gcd2_rate\": {:.6},", p2.ec_gcd2_rate);
    let _ = writeln!(s, "    \"ec_gcd3_rate\": {:.6},", p2.ec_gcd3_rate);
    let _ = writeln!(s, "    \"ec_gcd5_rate\": {:.6},", p2.ec_gcd5_rate);
    let _ = writeln!(
        s,
        "    \"matched_lp_fb_ec_m2_28b\": {:.10}",
        p2.matched_lp_fb_ec_m2_28b
    );
    let _ = writeln!(s, "  }},");

    // Panel 2 smooth cells
    let _ = writeln!(s, "  \"panel2_smooth_cells\": [");
    for (i, c) in p2.smooth_cells.iter().enumerate() {
        let comma = if i + 1 < p2.smooth_cells.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"bits\": {}, \"p\": {}, \"u\": {}, \"b_bound\": {}, \"dickman_rho\": {:.8}, \"fpstar_rate\": {:.8}, \"ec_coord_rate\": {:.8}, \"coord_vs_fpstar_ratio\": {:.6}, \"coord_vs_fpstar_z\": {:.6}, \"ec_fb_points\": {}, \"ec_m2_existential_emp\": {:.8}, \"ec_m2_existential_theory\": {:.8}, \"ec_m2_random_pair_density\": {:.12}, \"ec_m2_random_pair_theory\": {:.12}, \"dickman_over_ec_m2_existential\": {:.6}}}{comma}",
            c.bits,
            c.p,
            c.u,
            c.b_bound,
            c.dickman_rho,
            c.fpstar_rate,
            c.ec_coord_rate,
            c.coord_vs_fpstar_ratio,
            c.coord_vs_fpstar_z,
            c.ec_fb_points,
            c.ec_m2_existential_emp,
            c.ec_m2_existential_theory,
            c.ec_m2_random_pair_density,
            c.ec_m2_random_pair_theory,
            c.dickman_over_ec_m2_existential
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 2 homomorphism rows
    let _ = writeln!(s, "  \"panel2_hom_rows\": [");
    for (i, r) in p2.hom_rows.iter().enumerate() {
        let comma = if i + 1 < p2.hom_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"bits\": {}, \"p\": {}, \"n_order\": {}, \"triples\": {}, \"fpstar_mul_hom_hits\": {}, \"fpstar_smooth_lift_checked\": {}, \"fpstar_smooth_lift_valid\": {}, \"ec_mul_hom_hits\": {}, \"ec_add_hom_hits\": {}, \"ec_gcd2_cond_total\": {}, \"ec_gcd2_cond_hits\": {}, \"ec_gcd3_cond_total\": {}, \"ec_gcd3_cond_hits\": {}, \"ec_gcd5_cond_total\": {}, \"ec_gcd5_cond_hits\": {}}}{comma}",
            r.bits,
            r.p,
            r.n_order,
            r.triples,
            r.fpstar_mul_hom_hits,
            r.fpstar_smooth_lift_checked,
            r.fpstar_smooth_lift_valid,
            r.ec_mul_hom_hits,
            r.ec_add_hom_hits,
            r.ec_gcd2_cond_total,
            r.ec_gcd2_cond_hits,
            r.ec_gcd3_cond_total,
            r.ec_gcd3_cond_hits,
            r.ec_gcd5_cond_total,
            r.ec_gcd5_cond_hits
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 3 summary
    let _ = writeln!(s, "  \"panel3_summary\": {{");
    let _ = writeln!(s, "    \"total_solves\": {},", p3.total_solves);
    let _ = writeln!(s, "    \"total_verified\": {},", p3.total_verified);
    let _ = writeln!(
        s,
        "    \"slope_fpstar_ic_direct_ops30\": {:.6},",
        p3.slope_fpstar_ic_direct_ops30
    );
    let _ = writeln!(
        s,
        "    \"slope_fpstar_ic_ratrec_ops30\": {:.6},",
        p3.slope_fpstar_ic_ratrec_ops30
    );
    let _ = writeln!(
        s,
        "    \"slope_fpstar_rho_ops30\": {:.6},",
        p3.slope_fpstar_rho_ops30
    );
    let _ = writeln!(
        s,
        "    \"slope_ec_rho_group_ops\": {:.6},",
        p3.slope_ec_rho_group_ops
    );
    let _ = writeln!(
        s,
        "    \"slope_ec_rho_ops30\": {:.6},",
        p3.slope_ec_rho_ops30
    );
    let _ = writeln!(
        s,
        "    \"slope_ec_ic_m2_group_ops\": {:.6},",
        p3.slope_ec_ic_m2_group_ops
    );
    let _ = writeln!(
        s,
        "    \"slope_ec_ic_m2_ops30\": {:.6},",
        p3.slope_ec_ic_m2_ops30
    );
    let _ = writeln!(
        s,
        "    \"ec_ic_m2_over_rho_30b_ops\": {:.6},",
        p3.ec_ic_m2_over_rho_30b_ops
    );
    let _ = writeln!(
        s,
        "    \"ec_ic_m2_over_rho_30b_ops30\": {:.6},",
        p3.ec_ic_m2_over_rho_30b_ops30
    );
    let _ = writeln!(
        s,
        "    \"fpstar_ic_ratrec_vs_rho_34b_ops30\": {:.6}",
        p3.fpstar_ic_ratrec_vs_rho_34b_ops30
    );
    let _ = writeln!(s, "  }},");

    // Panel 3 rows
    let _ = writeln!(s, "  \"panel3_rows\": [");
    for (i, r) in p3.rows.iter().enumerate() {
        let comma = if i + 1 < p3.rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "    {{\"bits\": {}, \"p\": {}, \"q_fpstar\": {}, \"n_ec\": {}, \"targets\": {}, \"fpstar_ic_direct_ops\": {:.4}, \"fpstar_ic_direct_ops30\": {:.4}, \"fpstar_ic_direct_us\": {:.4}, \"fpstar_ic_ratrec_ops\": {:.4}, \"fpstar_ic_ratrec_ops30\": {:.4}, \"fpstar_ic_ratrec_us\": {:.4}, \"fpstar_rho_ops\": {:.4}, \"fpstar_rho_ops30\": {:.4}, \"fpstar_rho_us\": {:.4}, \"ec_rho_group_ops\": {:.4}, \"ec_rho_ops30\": {:.4}, \"ec_rho_us\": {:.4}, \"ec_ic_m2_group_ops\": {}, \"ec_ic_m2_ops30\": {}, \"ec_ic_m2_us\": {}, \"ec_ic_m2_over_ec_rho_ops\": {}, \"all_verified\": {}}}{comma}",
            r.bits,
            r.p,
            r.q_fpstar,
            r.n_ec,
            r.targets,
            r.fpstar_ic_direct_ops,
            r.fpstar_ic_direct_ops30,
            r.fpstar_ic_direct_us,
            r.fpstar_ic_ratrec_ops,
            r.fpstar_ic_ratrec_ops30,
            r.fpstar_ic_ratrec_us,
            r.fpstar_rho_ops,
            r.fpstar_rho_ops30,
            r.fpstar_rho_us,
            r.ec_rho_group_ops,
            r.ec_rho_ops30,
            r.ec_rho_us,
            opt_f64(r.ec_ic_m2_group_ops),
            opt_f64(r.ec_ic_m2_ops30),
            opt_f64(r.ec_ic_m2_us),
            opt_f64(r.ec_ic_m2_over_ec_rho_ops),
            r.all_verified
        );
    }
    let _ = writeln!(s, "  ]");
    let _ = writeln!(s, "}}");
    s
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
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
            other => panic!("unknown flag: {other}"),
        }
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let t0 = Instant::now();
    let cfg = load_seeds_config(&seeds_path);
    let mut all_bits = cfg.panel3_bits.clone();
    for &b in &cfg.panel1_bits {
        if !all_bits.contains(&b) {
            all_bits.push(b);
        }
    }
    for &b in &cfg.panel2_bits {
        if !all_bits.contains(&b) {
            all_bits.push(b);
        }
    }
    all_bits.sort_unstable();

    let reg = build_group_registry(&all_bits, &cfg);
    let p1 = run_panel1(&reg, &cfg);
    let p2 = run_panel2(&reg, &cfg);
    let p3 = run_panel3(&reg, &cfg);
    let wall_s = t0.elapsed().as_secs_f64();

    let json = render_results_json(&p1, &p2, &p3, wall_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        std::fs::create_dir_all(parent).expect("create out dir");
    }
    std::fs::write(&out_path, &json).expect("write results.json");

    println!(
        "Wave 70C complete in {wall_s:.3}s | P1: dir={}/{}, rat={}/{}, rho={}/{} (slopes {:.3}/{:.3}/{:.3}, 34b speedup {:.1}x/{:.1}x) | P2: hom={}/{} vs EC mul={}, max|Z|={:.2} | P3: {}/{} verified (slopes Fp*IC={:.3}, Fp*Rho={:.3}, ECRho={:.3}, ECm2={:.3})",
        p1.direct_verified,
        p1.total_targets,
        p1.ratrec_verified,
        p1.total_targets,
        p1.rho_verified,
        p1.total_targets,
        p1.direct_ols_slope,
        p1.ratrec_ols_slope,
        p1.rho_ols_slope,
        p1.speedup_34b_direct,
        p1.speedup_34b_ratrec,
        p2.total_fpstar_hom_hits,
        p2.total_hom_triples,
        p2.total_ec_mul_hits,
        p2.max_abs_z_coord_vs_fpstar,
        p3.total_verified,
        p3.total_solves,
        p3.slope_fpstar_ic_ratrec_ops30,
        p3.slope_fpstar_rho_ops30,
        p3.slope_ec_rho_group_ops,
        p3.slope_ec_ic_m2_group_ops
    );
}

#[cfg(test)]
mod tests {
    use crate::arith::{
        dickman_rho_exact, factor_complete, find_safe_prime_group, isqrt_u64, largest_prime_factor,
        mul_mod, pow_mod, rational_reconstruct,
    };
    use crate::ec::find_prime_order_curve;
    use crate::ec_solvers::{ec_ic_m2, ec_rho_w16, SignedUfModN};
    use crate::fpstar_solvers::{fpstar_ic_direct, fpstar_ic_ratrec, fpstar_rho_w16, solve_sparse_mod_q};
    use crate::prng::SplitMix64;

    #[test]
    fn test_dickman_rho_numerical_agreement() {
        // Numerically integrate u * rho'(u) = -rho(u - 1) on [1, 4] via RK4
        let steps = 3000usize; // 1000 steps per unit interval
        let h = 1.0 / 1000.0;
        let mut rho = vec![1.0f64; steps + 1];
        for i in 1000..steps {
            let u = (i as f64) * h;
            let k1 = -rho[i - 1000] / u;
            let k2 = -0.5 * (rho[i - 1000] + rho[i + 1 - 1000]) / (u + 0.5 * h);
            let k3 = k2;
            let k4 = -rho[i + 1 - 1000] / (u + h);
            rho[i + 1] = rho[i] + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        }
        assert!((rho[2000] - dickman_rho_exact(2)).abs() < 1e-6);
        assert!((rho[3000] - dickman_rho_exact(3)).abs() < 1e-6);
        // Integrate [3, 4]
        let mut rho4 = rho[3000];
        for j in 0..1000 {
            let u = 3.0 + (j as f64) * h;
            let k1 = -rho[2000 + j] / u;
            let k2 = -0.5 * (rho[2000 + j] + rho[2000 + j + 1]) / (u + 0.5 * h);
            let k4 = -rho[2000 + j + 1] / (u + h);
            rho4 += (h / 6.0) * (k1 + 4.0 * k2 + k4);
        }
        assert!((rho4 - dickman_rho_exact(4)).abs() < 1e-6);
    }

    #[test]
    fn test_rational_reconstruction_and_sign_cancel() {
        let mut rng = SplitMix64::new(42);
        let grp = find_safe_prime_group(24, &mut rng);
        let sqrt_p = isqrt_u64(grp.p);
        for _ in 0..200 {
            let a = rng.gen_range_inclusive(1, grp.q - 1);
            let v = pow_mod(grp.g, a, grp.p);
            if let Some((neg, num, den, _)) = rational_reconstruct(v, grp.p, sqrt_p) {
                let lhs = mul_mod(v, den, grp.p);
                let rhs = if neg { grp.p - num } else { num };
                assert_eq!(lhs, rhs);
                // Squaring cancels sign identically in G_q
                let lhs2 = mul_mod(lhs, lhs, grp.p);
                let rhs2 = mul_mod(num, num, grp.p);
                assert_eq!(lhs2, rhs2);
            }
        }
    }

    #[test]
    fn test_exact_factorization_and_lpf() {
        for &n in &[1u64, 2, 12, 97, 1009, 2 * 3 * 5 * 101 * 1009, 1_000_000_007] {
            let facs = factor_complete(n);
            let mut prod = 1u64;
            let mut max_p = 1u64;
            for (p, e) in facs {
                prod *= p.pow(e);
                if p > max_p {
                    max_p = p;
                }
            }
            assert_eq!(prod, n);
            assert_eq!(largest_prime_factor(n), max_p);
        }
    }

    #[test]
    fn test_sparse_mod_q_solver() {
        let q = 100_003u64;
        let x_true = [12345u64, 67890, 54321, 11111];
        let mat = vec![
            (vec![(0, 2), (1, -1)], (2 * x_true[0] + q - x_true[1]) % q),
            (vec![(1, 3), (2, 1)], (3 * x_true[1] + x_true[2]) % q),
            (vec![(2, -2), (3, 5)], (5 * x_true[3] + 2 * (q - x_true[2])) % q),
            (vec![(0, 1), (3, 1)], (x_true[0] + x_true[3]) % q),
            (vec![(0, 1), (2, 1)], (x_true[0] + x_true[2]) % q),
        ];
        let (sol, _, _) = solve_sparse_mod_q(4, &mat, q);
        assert_eq!(sol.unwrap(), x_true);
    }

    #[test]
    fn test_fpstar_solvers_live_22b() {
        let mut rng = SplitMix64::new(7003);
        let grp = find_safe_prime_group(22, &mut rng);
        let k_true = rng.gen_range_inclusive(2, grp.q - 2);
        let h = pow_mod(grp.g, k_true, grp.p);

        let r1 = fpstar_ic_direct(22, grp.p, grp.q, grp.g, h, &mut rng);
        assert!(r1.verified && r1.k_rec == k_true);

        let r2 = fpstar_ic_ratrec(22, grp.p, grp.q, grp.g, h, &mut rng);
        assert!(r2.verified && r2.k_rec == k_true);

        let r3 = fpstar_rho_w16(grp.p, grp.q, grp.g, h, &mut rng);
        assert!(r3.verified && r3.k_rec == k_true);
    }

    #[test]
    fn test_ec_solvers_live_18b() {
        let mut rng = SplitMix64::new(7004);
        let grp = find_safe_prime_group(18, &mut rng);
        let curve = find_prime_order_curve(grp.p, &mut rng);
        let k_true = rng.gen_range_inclusive(2, curve.order - 2);
        let q_pt = curve.mul(k_true, curve.g);

        let r_rho = ec_rho_w16(&curve, q_pt, &mut rng);
        assert!(r_rho.verified && r_rho.k_rec == k_true);

        let r_m2 = ec_ic_m2(&curve, q_pt, &mut rng);
        assert!(r_m2.verified && r_m2.k_rec == k_true);
    }

    #[test]
    fn test_signed_uf_mod_n() {
        let n = 10007u64;
        let xs = [100u64, 250, 777, 4321];
        let mut uf = SignedUfModN::new(4, n);
        uf.add_relation(0, 1, 1, 1, (xs[0] + xs[1]) % n);
        uf.add_relation(1, 1, 2, -1, (xs[1] + n - xs[2]) % n);
        uf.add_relation(2, 1, 0, -1, (xs[2] + n - xs[0]) % n);
        uf.add_relation(2, 1, 3, 1, (xs[2] + xs[3]) % n);
        assert_eq!(uf.solved_count, 4);
        for (i, &expected) in xs.iter().enumerate() {
            assert_eq!(uf.get_value(i), Some(expected));
        }
    }
}
