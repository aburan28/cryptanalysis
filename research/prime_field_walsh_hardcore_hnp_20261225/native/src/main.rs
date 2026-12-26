#![forbid(unsafe_code)]

mod ec;
mod lll;
mod panel1;
mod panel2a;
mod panel2b;
mod prng;

use panel1::{run_panel1, Panel1Output};
use panel2a::{run_panel2a, Panel2AOutput};
use panel2b::{run_panel2b, Panel2BOutput};
use prng::SeedManifest;
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn json_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "null".to_string()
    }
}

fn serialize_results(
    manifest: &SeedManifest,
    p1: &Panel1Output,
    p2a: &Panel2AOutput,
    p2b: &Panel2BOutput,
    wall_s: f64,
) -> String {
    let mut s = String::with_capacity(262_144);
    let _ = writeln!(s, "{{");
    let _ = writeln!(s, "  \"study_id\": \"{}\",", manifest.study_id);
    let _ = writeln!(s, "  \"master_seed\": {},", manifest.master_seed);
    let _ = writeln!(s, "  \"total_wall_s\": {:.4},", wall_s);

    // Panel 1 summary
    let _ = writeln!(s, "  \"panel1_summary\": {{");
    let _ = writeln!(s, "    \"total_curves\": {},", p1.total_curves);
    let _ = writeln!(s, "    \"total_cells\": {},", p1.total_cells);
    let _ = writeln!(
        s,
        "    \"max_fwht_crosscheck_diff\": {},",
        p1.max_fwht_crosscheck_diff
    );
    let _ = writeln!(s, "    \"max_parseval_diff\": {},", p1.max_parseval_diff);
    let _ = writeln!(s, "    \"inv_beta_ols\": {},", json_f64(p1.inv_beta_ols));
    let _ = writeln!(
        s,
        "    \"inv_beta_ols_se\": {},",
        json_f64(p1.inv_beta_ols_se)
    );
    let _ = writeln!(s, "    \"fwd_beta_ols\": {},", json_f64(p1.fwd_beta_ols));
    let _ = writeln!(
        s,
        "    \"fwd_beta_ols_se\": {},",
        json_f64(p1.fwd_beta_ols_se)
    );
    let _ = writeln!(s, "    \"all_beta_ols\": {},", json_f64(p1.all_beta_ols));
    let _ = writeln!(
        s,
        "    \"cold_2beta_inv_ols\": {},",
        json_f64(2.0 * p1.inv_beta_ols)
    );
    let _ = writeln!(
        s,
        "    \"cold_2beta_fwd_ols\": {},",
        json_f64(2.0 * p1.fwd_beta_ols)
    );
    let _ = writeln!(
        s,
        "    \"inv_mean_abs_z_norm\": {},",
        json_f64(p1.inv_mean_abs_z_norm)
    );
    let _ = writeln!(
        s,
        "    \"fwd_mean_abs_z_norm\": {},",
        json_f64(p1.fwd_mean_abs_z_norm)
    );
    let _ = writeln!(
        s,
        "    \"inv_mean_abs_z_w3\": {},",
        json_f64(p1.inv_mean_abs_z_w3)
    );
    let _ = writeln!(
        s,
        "    \"fwd_mean_abs_z_w3\": {},",
        json_f64(p1.fwd_mean_abs_z_w3)
    );
    let _ = writeln!(
        s,
        "    \"inv_geom_ratio_norm\": {},",
        json_f64(p1.inv_geom_ratio_norm)
    );
    let _ = writeln!(
        s,
        "    \"fwd_geom_ratio_norm\": {},",
        json_f64(p1.fwd_geom_ratio_norm)
    );
    let _ = writeln!(
        s,
        "    \"min_anf_gap_from_b\": {},",
        p1.min_anf_gap_from_b
    );
    let _ = writeln!(
        s,
        "    \"max_anf_gap_from_b\": {},",
        p1.max_anf_gap_from_b
    );
    let _ = writeln!(
        s,
        "    \"min_inv_18b_beta_hat\": {},",
        json_f64(p1.min_inv_18b_beta_hat)
    );
    let _ = writeln!(
        s,
        "    \"min_fwd_18b_beta_hat\": {},",
        json_f64(p1.min_fwd_18b_beta_hat)
    );
    let _ = writeln!(
        s,
        "    \"min_mul_z_norm\": {},",
        json_f64(p1.min_mul_z_norm)
    );
    let _ = writeln!(
        s,
        "    \"max_planted_18b_eps25_z\": {},",
        json_f64(p1.max_planted_18b_eps25_z)
    );
    let _ = writeln!(s, "    \"all_quad_deg_eq_2\": {}", p1.all_quad_deg_eq_2);
    let _ = writeln!(s, "  }},");

    // Panel 1 cells
    let _ = writeln!(s, "  \"panel1_cells\": [");
    for (i, c) in p1.cells.iter().enumerate() {
        let comma = if i + 1 == p1.cells.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"curve_idx\":{},\"family\":\"{}\",\"bits\":{},\"p\":{},\"order\":{},\"alpha\":{},\"direction\":\"{}\",\"predicate\":\"{}\",\"active_m\":{},\"eps_max\":{},\"norm_max\":{},\"beta_hat\":{},\"w_eq1\":{},\"w_le2\":{},\"w_le3\":{},\"anf_deg\":{},\"z_norm\":{},\"z_w1\":{},\"z_w3\":{},\"null_norm_mean\":{},\"null_anf_min\":{}}}{}",
            c.curve_idx,
            c.family,
            c.bits,
            c.p,
            c.order,
            json_f64(c.alpha),
            c.direction,
            c.predicate,
            c.stats.active_m,
            json_f64(c.stats.eps_max),
            json_f64(c.stats.norm_max),
            json_f64(c.stats.beta_hat),
            json_f64(c.stats.w_eq1),
            json_f64(c.stats.w_le2),
            json_f64(c.stats.w_le3),
            c.stats.anf_deg,
            json_f64(c.z_norm),
            json_f64(c.z_w1),
            json_f64(c.z_w3),
            json_f64(c.null_norm_mean),
            c.null_anf_min,
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 1 positive controls
    let _ = writeln!(s, "  \"panel1_pos_controls\": [");
    for (i, r) in p1.pos_controls.iter().enumerate() {
        let comma = if i + 1 == p1.pos_controls.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"curve_idx\":{},\"bits\":{},\"p\":{},\"mul_eps_max\":{},\"mul_w1\":{},\"mul_anf_deg\":{},\"mul_z_norm\":{},\"quad_anf_deg\":{},\"quad_w_le2\":{}}}{}",
            r.curve_idx,
            r.bits,
            r.p,
            json_f64(r.mul_eps_max),
            json_f64(r.mul_w1),
            r.mul_anf_deg,
            json_f64(r.mul_z_norm),
            r.quad_anf_deg,
            json_f64(r.quad_w_le2),
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    let _ = writeln!(s, "  \"panel1_planted_linear\": [");
    for (i, r) in p1.planted_linear.iter().enumerate() {
        let comma = if i + 1 == p1.planted_linear.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"bits\":{},\"eps_target\":{},\"eps_measured\":{},\"recovered_exact_mask\":{},\"z_norm\":{}}}{}",
            r.bits,
            json_f64(r.eps_target),
            json_f64(r.eps_measured),
            r.recovered_exact_mask,
            json_f64(r.z_norm),
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 2A summary
    let _ = writeln!(s, "  \"panel2a_summary\": {{");
    let _ = writeln!(s, "    \"total_hnp_trials\": {},", p2a.total_hnp_trials);
    let _ = writeln!(s, "    \"total_hnp_verified\": {},", p2a.total_hnp_verified);
    let _ = writeln!(s, "    \"total_maj_trials\": {},", p2a.total_maj_trials);
    let _ = writeln!(s, "    \"total_maj_verified\": {},", p2a.total_maj_verified);
    let _ = writeln!(s, "    \"total_rho_trials\": {},", p2a.total_rho_trials);
    let _ = writeln!(s, "    \"total_rho_verified\": {},", p2a.total_rho_verified);
    let _ = writeln!(s, "    \"rho_ols_slope\": {},", json_f64(p2a.rho_ols_slope));
    let _ = writeln!(s, "    \"parity_fixture_n\": {},", p2a.parity_fixture_n);
    let _ = writeln!(
        s,
        "    \"parity_fixture_measured\": {},",
        json_f64(p2a.parity_fixture_measured)
    );
    let _ = writeln!(
        s,
        "    \"parity_fixture_exact\": {}",
        json_f64(p2a.parity_fixture_exact)
    );
    let _ = writeln!(s, "  }},");

    let _ = writeln!(s, "  \"panel2a_slopes\": [");
    for (i, r) in p2a.slopes.iter().enumerate() {
        let comma = if i + 1 == p2a.slopes.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"beta\":{},\"expected_2beta\":{},\"measured_ols_slope\":{},\"ols_se\":{},\"maj_ols_slope\":{},\"beats_rho_slope\":{}}}{}",
            json_f64(r.beta),
            json_f64(r.expected_2beta),
            json_f64(r.measured_ols_slope),
            json_f64(r.ols_se),
            json_f64(r.maj_ols_slope),
            r.beats_rho_slope,
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    let _ = writeln!(s, "  \"panel2a_cells\": [");
    for (i, r) in p2a.cells.iter().enumerate() {
        let comma = if i + 1 == p2a.cells.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"bits\":{},\"order\":{},\"beta\":{},\"eps\":{},\"trials\":{},\"verified\":{},\"mean_queries\":{},\"wall_ms\":{},\"mem_words\":{},\"rho_mean_ops\":{},\"ratio_to_rho\":{}}}{}",
            r.bits,
            r.order,
            json_f64(r.beta),
            json_f64(r.eps),
            r.trials,
            r.verified,
            json_f64(r.mean_queries),
            json_f64(r.wall_ms),
            r.mem_words,
            json_f64(r.rho_mean_ops),
            json_f64(r.ratio_to_rho),
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    let _ = writeln!(s, "  \"panel2a_rho\": [");
    for (i, r) in p2a.rho_rows.iter().enumerate() {
        let comma = if i + 1 == p2a.rho_rows.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"bits\":{},\"order\":{},\"targets\":{},\"verified\":{},\"mean_ops\":{},\"s_rho\":{}}}{}",
            r.bits,
            r.order,
            r.targets,
            r.verified,
            json_f64(r.mean_ops),
            json_f64(r.s_rho),
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    let _ = writeln!(s, "  \"panel2a_distinct_preimage\": [");
    for (i, r) in p2a.distinct_preimage.iter().enumerate() {
        let comma = if i + 1 == p2a.distinct_preimage.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"mode\":\"{}\",\"verified\":{},\"trials\":{},\"mean_queries\":{}}}{}",
            r.mode,
            r.verified,
            r.trials,
            json_f64(r.mean_queries),
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    // Panel 2B summary
    let _ = writeln!(s, "  \"panel2b_summary\": {{");
    let _ = writeln!(
        s,
        "    \"advice_cell_count\": {},",
        p2b.advice_cells.len()
    );
    let _ = writeln!(
        s,
        "    \"min_anom_gamma_c3\": {},",
        json_f64(p2b.min_anom_gamma_c3)
    );
    let _ = writeln!(
        s,
        "    \"max_ordinary_abs_gamma\": {},",
        json_f64(p2b.max_ordinary_abs_gamma)
    );
    let _ = writeln!(
        s,
        "    \"max_null1_abs_gamma\": {},",
        json_f64(p2b.max_null1_abs_gamma)
    );
    let _ = writeln!(
        s,
        "    \"max_null2_abs_gamma\": {},",
        json_f64(p2b.max_null2_abs_gamma)
    );
    let _ = writeln!(
        s,
        "    \"max_null3_abs_gamma\": {},",
        json_f64(p2b.max_null3_abs_gamma)
    );
    let _ = writeln!(
        s,
        "    \"min_ordinary_entropy_ratio\": {},",
        json_f64(p2b.min_ordinary_entropy_ratio)
    );
    let _ = writeln!(s, "    \"total_dp_trials\": {},", p2b.total_dp_trials);
    let _ = writeln!(s, "    \"total_dp_verified\": {},", p2b.total_dp_verified);
    let _ = writeln!(
        s,
        "    \"min_st2_over_n_charged\": {},",
        json_f64(p2b.min_st2_over_n_charged)
    );
    let _ = writeln!(
        s,
        "    \"min_st2_over_n_thinned\": {},",
        json_f64(p2b.min_st2_over_n_thinned)
    );
    let _ = writeln!(
        s,
        "    \"min_secp256k1_log2_st2_cold\": {}",
        json_f64(p2b.min_secp256k1_log2_st2_cold)
    );
    let _ = writeln!(s, "  }},");

    let _ = writeln!(s, "  \"panel2b_advice\": [");
    for (i, r) in p2b.advice_cells.iter().enumerate() {
        let comma = if i + 1 == p2b.advice_cells.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"bits\":{},\"p\":{},\"order\":{},\"curve_type\":\"{}\",\"design\":\"{}\",\"theta\":{},\"d_size\":{},\"c1_poly_deg\":{},\"gamma_c1\":{},\"c2_bm_len\":{},\"gamma_c2\":{},\"c3_matched\":\"{}\",\"gamma_c3\":{},\"c4_entropy_ratio\":{}}}{}",
            r.bits,
            r.p,
            r.order,
            r.curve_type,
            r.design,
            json_f64(r.theta),
            r.d_size,
            r.c1_poly_deg,
            json_f64(r.gamma_c1),
            r.c2_bm_len,
            json_f64(r.gamma_c2),
            r.c3_matched,
            json_f64(r.gamma_c3),
            json_f64(r.c4_entropy_ratio),
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    let _ = writeln!(s, "  \"panel2b_dp\": [");
    for (i, r) in p2b.dp_rows.iter().enumerate() {
        let comma = if i + 1 == p2b.dp_rows.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"bits\":{},\"order\":{},\"stride_m\":{},\"s_raw\":{},\"s_comp\":{},\"targets\":{},\"verified\":{},\"mean_t_online\":{},\"mean_t_decomp\":{},\"mean_t_total\":{},\"st2_over_n_charged\":{},\"st2_over_n_thinned\":{}}}{}",
            r.bits,
            r.order,
            r.stride_m,
            r.s_raw,
            r.s_comp,
            r.targets,
            r.verified,
            json_f64(r.mean_t_online),
            json_f64(r.mean_t_decomp),
            json_f64(r.mean_t_total),
            json_f64(r.st2_over_n_charged),
            json_f64(r.st2_over_n_thinned),
            comma
        );
    }
    let _ = writeln!(s, "  ],");

    let _ = writeln!(s, "  \"panel2b_secp256k1\": [");
    for (i, r) in p2b.secp256k1_rows.iter().enumerate() {
        let comma = if i + 1 == p2b.secp256k1_rows.len() { "" } else { "," };
        let _ = writeln!(
            s,
            "    {{\"log2_s\":{},\"log2_t_generic\":{},\"log2_st2_cold_gamma0\":{},\"log2_st2_stride16_charged\":{},\"log2_st2_hyp_gamma010\":{},\"log2_st2_hyp_gamma025\":{},\"log2_st2_hyp_gamma050\":{}}}{}",
            r.log2_s,
            json_f64(r.log2_t_generic),
            json_f64(r.log2_st2_cold_gamma0),
            json_f64(r.log2_st2_stride16_charged),
            json_f64(r.log2_st2_hyp_gamma010),
            json_f64(r.log2_st2_hyp_gamma025),
            json_f64(r.log2_st2_hyp_gamma050),
            comma
        );
    }
    let _ = writeln!(s, "  ]");
    let _ = writeln!(s, "}}");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            _ => i += 1,
        }
    }
    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("Usage: prime_walsh_hnp --seeds <SEEDS.json> --out <results.json>");
        std::process::exit(2);
    }

    let t0 = Instant::now();
    let seed_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let manifest = SeedManifest::parse(&seed_text).expect("parse SEEDS.json");

    let p1 = run_panel1(&manifest);
    let p2a = run_panel2a(&manifest);
    let p2b = run_panel2b(&manifest);
    let wall_s = t0.elapsed().as_secs_f64();

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    let json = serialize_results(&manifest, &p1, &p2a, &p2b, wall_s);
    fs::write(&out_path, json).expect("write results.json");

    println!(
        "Wave 51D complete in {:.2}s | P1: {} curves, inv_beta_ols={:.4}, fwd_beta_ols={:.4}, min_mul_z={:.1} | P2A: HNP {}/{}, Maj {}/{}, Rho {}/{} (slope={:.3}) | P2B: anom_gamma_c3={:.3}, ord_max_gamma={:.3}, DP {}/{} (min_ST2/N={:.3})",
        wall_s,
        p1.total_curves,
        p1.inv_beta_ols,
        p1.fwd_beta_ols,
        p1.min_mul_z_norm,
        p2a.total_hnp_verified,
        p2a.total_hnp_trials,
        p2a.total_maj_verified,
        p2a.total_maj_trials,
        p2a.total_rho_verified,
        p2a.total_rho_trials,
        p2a.rho_ols_slope,
        p2b.min_anom_gamma_c3,
        p2b.max_ordinary_abs_gamma,
        p2b.total_dp_verified,
        p2b.total_dp_trials,
        p2b.min_st2_over_n_charged
    );
}

#[cfg(test)]
mod tests {
    use crate::ec::{find_smart_lift_delta, generate_anomalous_and_twin, generate_curve, inv_mod, mul_mod, smart_padic_log};
    use crate::lll::solve_hnp_kannan;
    use crate::panel1::{anf_degree, direct_wh_coeff, fwht_inplace, mobius_f2_inplace};
    use crate::panel2a::{parity_fixture_fourier_coeff, pollard_rho_w16, solve_phase_hnp, HnpParams, OracleMode};
    use crate::panel2b::{berlekamp_massey_fq, newton_interp_degree_fp};
    use crate::prng::SplitMix64;
    use std::f64::consts::PI;

    #[test]
    fn test_fwht_exact_parseval_and_involution() {
        let b = 8usize;
        let dom = 1usize << b;
        let mut rng = SplitMix64::new(42);
        let mut f = vec![0i64; dom];
        for v in &mut f {
            *v = if (rng.next_u64() & 1) == 1 { -1 } else { 1 };
        }
        let mut spec = f.clone();
        fwht_inplace(&mut spec);
        for mask in [0, 1, 7, 42, 128, 255] {
            assert_eq!(spec[mask], direct_wh_coeff(&f, mask));
        }
        let psum: i128 = spec.iter().map(|&c| (c as i128) * (c as i128)).sum();
        assert_eq!(psum, (dom as i128) * (dom as i128));
        fwht_inplace(&mut spec);
        for i in 0..dom {
            assert_eq!(spec[i], (dom as i64) * f[i]);
        }
    }

    #[test]
    fn test_mobius_f2_involution_and_degree() {
        let b = 6usize;
        let dom = 1usize << b;
        let mut quad = vec![0u8; dom];
        for (x, q) in quad.iter_mut().enumerate().take(dom) {
            *q = (((x & 1) & ((x >> 1) & 1)) ^ ((x >> 3) & 1)) as u8;
        }
        assert_eq!(anf_degree(&quad), 2);
        let mut tmp = quad.clone();
        mobius_f2_inplace(&mut tmp);
        mobius_f2_inplace(&mut tmp);
        assert_eq!(tmp, quad);
    }

    #[test]
    fn test_smart_anomalous_padic_log_exact_dlog() {
        let mut rng = SplitMix64::new(777);
        let (anom, twin) = generate_anomalous_and_twin(12, &mut rng);
        assert_eq!(anom.order, anom.p);
        assert_ne!(twin.order, twin.p);
        let delta_b = find_smart_lift_delta(&anom).expect("non-canonical lift");
        let lg = smart_padic_log(&anom, anom.g, delta_b).unwrap();
        let inv_lg = inv_mod(lg, anom.p).unwrap();
        for k in [1u64, 7, 42, 319, anom.p - 1] {
            let pt = anom.scalar_mul(k, anom.g);
            let lp = smart_padic_log(&anom, pt, delta_b).unwrap();
            let k_rec = mul_mod(lp, inv_lg, anom.p);
            assert_eq!(k_rec, k);
        }
    }

    #[test]
    fn test_kannan_lll_hnp_and_phase_conversion() {
        let mut rng = SplitMix64::new(999);
        let curve = generate_curve(16, "generic", &mut rng);
        let k = 12345 % (curve.order - 1) + 1;
        let q = curve.scalar_mul(k, curve.g);
        // Exact HNP test with small noise
        let mut rows = Vec::new();
        for _ in 0..14 {
            let t = 1 + rng.next_range(curve.order - 1);
            let exact = mul_mod(t, k, curve.order);
            let noise = rng.next_range((curve.order / 32).max(1));
            let u = (exact + noise) % curve.order;
            rows.push((t, u));
        }
        assert_eq!(solve_hnp_kannan(&curve, q, &rows, 16), Some(k));

        // Live phase-readoff conversion test
        let (ok, ops, _) = solve_phase_hnp(
            &curve,
            q,
            k,
            HnpParams {
                eps: 0.25,
                hnp_rows: 14,
                hnp_bits: 3,
                mode: OracleMode::PhaseCos,
            },
            &mut rng,
        );
        assert!(ok);
        assert!(ops > 0);
    }

    #[test]
    fn test_pollard_rho_and_parity_fixture() {
        let mut rng = SplitMix64::new(1337);
        let curve = generate_curve(14, "generic", &mut rng);
        let k = 1 + rng.next_range(curve.order - 1);
        let q = curve.scalar_mul(k, curve.g);
        let (rec, steps) = pollard_rho_w16(&curve, q, 16, &mut rng);
        assert_eq!(rec, Some(k));
        assert!(steps > 0);

        let fhat = parity_fixture_fourier_coeff(curve.order);
        assert!((fhat - 2.0 / PI).abs() < 1e-3);
    }

    #[test]
    fn test_newton_and_berlekamp_massey() {
        let p = 1009u64;
        // Quadratic f(x) = 3 x^2 + 5 x + 7 mod 1009 has exact degree 2
        let xs: Vec<u64> = (1..20).collect();
        let ys: Vec<u64> = xs.iter().map(|&x| (3 * x * x + 5 * x + 7) % p).collect();
        assert_eq!(newton_interp_degree_fp(&xs, &ys, p), 2);
        // Fibonacci sequence mod 1009 has Berlekamp-Massey linear complexity 2
        let mut fib = vec![1u64, 1u64];
        for i in 2..20 {
            fib.push((fib[i - 1] + fib[i - 2]) % p);
        }
        assert_eq!(berlekamp_massey_fq(&fib, p), 2);
    }
}
