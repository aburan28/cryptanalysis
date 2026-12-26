#![forbid(unsafe_code)]
//! Zero-dependency deterministic measurement harness for CORPUS-FINAL5-SCALAR-SUNIT-20261223
//! (`LEAD-EXO-ideas-corpus-algebraic-transforms`: ECDLP-IDEA-003, ECDLP-IDEA-008,
//! ECDLP-IDEA-007, ECDLP-IDEA-009, ECDLP-IDEA-011).

mod fp_ec;
mod mod1_scalar_power_pairing;
mod mod2_miller_sunit;
mod mod3_trace_zero;
mod mod4_elliptic_period;

use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use crate::fp_ec::OlsFit;
use crate::mod1_scalar_power_pairing::{Mod1Results, run_module_1};
use crate::mod2_miller_sunit::{Mod2Results, run_module_2};
use crate::mod3_trace_zero::{Mod3Results, run_module_3};
use crate::mod4_elliptic_period::{Mod4Results, run_module_4};

fn read_peak_rss_kb() -> u64 {
    if let Ok(txt) = fs::read_to_string("/proc/self/status") {
        for line in txt.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                if let Some(tok) = rest.split_whitespace().next() {
                    if let Ok(v) = tok.parse::<u64>() {
                        return v;
                    }
                }
            }
        }
    }
    0
}

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"se_slope\": {:.6}, \"ci95_lo\": {:.6}, \"ci95_hi\": {:.6}}}",
        fit.slope, fit.intercept, fit.r2, fit.se_slope, fit.ci95_lo, fit.ci95_hi
    )
}

fn render_json(
    m1: &Mod1Results,
    m2: &Mod2Results,
    m3: &Mod3Results,
    m4: &Mod4Results,
    elapsed_s: f64,
    peak_rss_kb: u64,
) -> String {
    let mut s = String::with_capacity(32768);
    let _ = writeln!(s, "{{");
    let _ = writeln!(s, "  \"experiment_id\": \"CORPUS-FINAL5-SCALAR-SUNIT-20261223\",");
    let _ = writeln!(s, "  \"atlas_lead\": \"LEAD-EXO-ideas-corpus-algebraic-transforms\",");
    let _ = writeln!(
        s,
        "  \"corpus_hypotheses\": [\"ECDLP-IDEA-003\", \"ECDLP-IDEA-008\", \"ECDLP-IDEA-007\", \"ECDLP-IDEA-009\", \"ECDLP-IDEA-011\"],"
    );
    let _ = writeln!(s, "  \"elapsed_s\": {:.6},", elapsed_s);
    let _ = writeln!(s, "  \"peak_rss_kb\": {},", peak_rss_kb);

    // Overall frozen decision check
    let exactness_ok = m1.cheon_oracle_verified == m1.total_ord_curves
        && m1.cheon_wrong_z_rejected == m1.total_ord_curves
        && m1.ss_nondegenerate_and_bilinear == m1.total_ss_curves
        && m1.ss_oracle_return_cheon_verified == m1.total_ss_curves
        && m1.ss_corrupt_cert_rejected == m1.total_ss_curves
        && m2.planted_accepted == m2.planted_total
        && m2.corrupted_rejected == m2.corrupted_total
        && m2.total_verified_solves == m2.total_curves * 3
        && m3.ss_anticommuting_trace_zero_pass == m3.ss_curves
        && m3.ss_scalar_compat_pass == m3.ss_curves
        && m3.pf_k3_tk_generator_verified == m3.pf_k3_curves
        && m3.pf_k3_oracle_transfer_and_descent_pass == m3.pf_k3_curves
        && m3.pf_k3_corrupt_frob_rejected == m3.pf_k3_curves
        && m4.verified_elliptic_solves == m4.total_curves
        && m4.verified_fp_star_solves == m4.total_curves
        && m4.verified_rho_solves == m4.total_curves
        && m4.even_symmetry_ok == m4.total_curves
        && m4.h_invariance_ok == m4.total_curves
        && m4.telescoping_bound_ok == m4.total_curves;

    let min_kd = m1
        .min_biquad_kappa_plus_delta
        .min(m1.min_bicubic_kappa_plus_delta);
    let all_five_falsified = exactness_ok
        && min_kd >= 0.50
        && m1.cheon_ops_fit.slope <= 0.30
        && m1.ord_self_weil_degenerate == m1.total_ord_curves
        && m1.mean_decay_delta_18b >= 0.50
        && m2.total_lattice_shortcuts == 0
        && m2.sunit_lambda_fit.slope >= 0.62
        && m3.total_trace_excluded == m3.total_points_checked
        && m3.total_public_distortion_transfers == 0
        && m3.pf_k3_public_distortion_transfers == 0
        && m4.fp_star_ops_fit.slope <= 0.20
        && m4.period_ec_ops_fit.slope >= 0.90;

    let verdict = if !exactness_ok {
        "INVALIDATED-EXACTNESS-CONTROL-FAILURE"
    } else if all_five_falsified {
        "ALL-FIVE-FINAL-CORPUS-HYPOTHESES-FALSIFIED"
    } else {
        "CANDIDATE-SUBRHO-SURVIVOR-REQUIRES-PROMOTION-AUDIT"
    };

    let _ = writeln!(s, "  \"exactness_ok\": {},", exactness_ok);
    let _ = writeln!(s, "  \"verdict\": \"{}\",", verdict);

    // Module 1
    let _ = writeln!(s, "  \"module_1_idea_003_008\": {{");
    let _ = writeln!(s, "    \"total_ord_curves\": {},", m1.total_ord_curves);
    let _ = writeln!(s, "    \"total_ss_curves\": {},", m1.total_ss_curves);
    let _ = writeln!(s, "    \"cheon_oracle_verified\": {},", m1.cheon_oracle_verified);
    let _ = writeln!(s, "    \"cheon_wrong_z_rejected\": {},", m1.cheon_wrong_z_rejected);
    let _ = writeln!(s, "    \"cheon_ops_fit\": {},", fmt_ols(&m1.cheon_ops_fit));
    let _ = writeln!(s, "    \"cheon_steps_fit\": {},", fmt_ols(&m1.cheon_steps_fit));
    let _ = writeln!(s, "    \"rho_ops_fit\": {},", fmt_ols(&m1.rho_ops_fit));
    let _ = writeln!(
        s,
        "    \"min_biquad_kappa_plus_delta\": {:.6},",
        m1.min_biquad_kappa_plus_delta
    );
    let _ = writeln!(
        s,
        "    \"min_bicubic_kappa_plus_delta\": {:.6},",
        m1.min_bicubic_kappa_plus_delta
    );
    let _ = writeln!(s, "    \"pooled_biquad_hits\": {},", m1.pooled_biquad_hits);
    let _ = writeln!(s, "    \"pooled_biquad_trials\": {},", m1.pooled_biquad_trials);
    let _ = writeln!(s, "    \"pooled_bicubic_hits\": {},", m1.pooled_bicubic_hits);
    let _ = writeln!(s, "    \"pooled_bicubic_trials\": {},", m1.pooled_bicubic_trials);
    let _ = writeln!(s, "    \"pooled_linear_hits\": {},", m1.pooled_linear_hits);
    let _ = writeln!(s, "    \"pooled_linear_trials\": {},", m1.pooled_linear_trials);
    let _ = writeln!(
        s,
        "    \"ord_self_weil_degenerate\": {},",
        m1.ord_self_weil_degenerate
    );
    let _ = writeln!(
        s,
        "    \"ord_endo_weil_degenerate\": {},",
        m1.ord_endo_weil_degenerate
    );
    let _ = writeln!(s, "    \"mean_depth_18b\": {:.6},", m1.mean_depth_18b);
    let _ = writeln!(
        s,
        "    \"mean_decay_delta_18b\": {:.6},",
        m1.mean_decay_delta_18b
    );
    let _ = writeln!(
        s,
        "    \"ss_nondegenerate_and_bilinear\": {},",
        m1.ss_nondegenerate_and_bilinear
    );
    let _ = writeln!(
        s,
        "    \"ss_oracle_return_cheon_verified\": {},",
        m1.ss_oracle_return_cheon_verified
    );
    let _ = writeln!(
        s,
        "    \"ss_corrupt_cert_rejected\": {},",
        m1.ss_corrupt_cert_rejected
    );
    let _ = writeln!(s, "    \"rung_rows\": [");
    for (idx, r) in m1.rung_rows.iter().enumerate() {
        let comma = if idx + 1 < m1.rung_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "      {{\"bits\": {}, \"stream\": \"{}\", \"ord_curves\": {}, \"mean_n\": {:.2}, \"mean_d\": {:.2}, \"mean_depth_t\": {:.2}, \"cheon_oracle_verified\": {}, \"cheon_wrong_z_rejected\": {}, \"mean_cheon_ops\": {:.2}, \"mean_cheon_steps\": {:.2}, \"mean_rho_ops\": {:.2}, \"biquad_trials\": {}, \"biquad_hits\": {}, \"biquad_kappa_plus_delta\": {:.6}, \"bicubic_trials\": {}, \"bicubic_hits\": {}, \"bicubic_kappa_plus_delta\": {:.6}, \"linear_ctrl_trials\": {}, \"linear_ctrl_hits\": {}, \"ord_self_weil_degenerate\": {}, \"ord_endo_weil_degenerate\": {}, \"mean_decay_delta_cycle\": {:.6}, \"ss_curves\": {}, \"ss_nondegenerate_and_bilinear\": {}, \"ss_oracle_return_cheon_verified\": {}, \"ss_corrupt_cert_rejected\": {}}}{}",
            r.bits,
            r.stream,
            r.ord_curves,
            r.mean_n,
            r.mean_d,
            r.mean_depth_t,
            r.cheon_oracle_verified,
            r.cheon_wrong_z_rejected,
            r.mean_cheon_ops,
            r.mean_cheon_steps,
            r.mean_rho_ops,
            r.biquad_trials,
            r.biquad_hits,
            r.biquad_kappa_plus_delta,
            r.bicubic_trials,
            r.bicubic_hits,
            r.bicubic_kappa_plus_delta,
            r.linear_ctrl_trials,
            r.linear_ctrl_hits,
            r.ord_self_weil_degenerate,
            r.ord_endo_weil_degenerate,
            r.mean_decay_delta_cycle,
            r.ss_curves,
            r.ss_nondegenerate_and_bilinear,
            r.ss_oracle_return_cheon_verified,
            r.ss_corrupt_cert_rejected,
            comma
        );
    }
    let _ = writeln!(s, "    ]");
    let _ = writeln!(s, "  }},");

    // Module 2
    let _ = writeln!(s, "  \"module_2_idea_007\": {{");
    let _ = writeln!(s, "    \"total_curves\": {},", m2.total_curves);
    let _ = writeln!(s, "    \"planted_accepted\": {},", m2.planted_accepted);
    let _ = writeln!(s, "    \"planted_total\": {},", m2.planted_total);
    let _ = writeln!(s, "    \"corrupted_rejected\": {},", m2.corrupted_rejected);
    let _ = writeln!(s, "    \"corrupted_total\": {},", m2.corrupted_total);
    let _ = writeln!(
        s,
        "    \"total_lattice_shortcuts\": {},",
        m2.total_lattice_shortcuts
    );
    let _ = writeln!(
        s,
        "    \"total_verified_solves\": {},",
        m2.total_verified_solves
    );
    let _ = writeln!(
        s,
        "    \"sunit_lambda_fit\": {},",
        fmt_ols(&m2.sunit_lambda_fit)
    );
    let _ = writeln!(
        s,
        "    \"bare_mitm_lambda_fit\": {},",
        fmt_ols(&m2.bare_mitm_lambda_fit)
    );
    let _ = writeln!(s, "    \"rho_lambda_fit\": {},", fmt_ols(&m2.rho_lambda_fit));
    let _ = writeln!(
        s,
        "    \"mean_sunit_over_mitm_ratio\": {:.6},",
        m2.mean_sunit_over_mitm_ratio
    );
    let _ = writeln!(
        s,
        "    \"mean_sunit_over_rho_18b\": {:.6},",
        m2.mean_sunit_over_rho_18b
    );
    let _ = writeln!(s, "    \"rung_rows\": [");
    for (idx, r) in m2.rung_rows.iter().enumerate() {
        let comma = if idx + 1 < m2.rung_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "      {{\"bits\": {}, \"stream\": \"{}\", \"curves\": {}, \"mean_n\": {:.2}, \"mean_b\": {:.2}, \"planted_accepted\": {}, \"planted_total\": {}, \"corrupted_rejected\": {}, \"corrupted_total\": {}, \"lattice_shortcuts\": {}, \"verified_solves_all_arms\": {}, \"mean_sunit_ops\": {:.2}, \"mean_bare_mitm_ops\": {:.2}, \"mean_rho_ops\": {:.2}, \"mean_yield_ratio\": {:.6}}}{}",
            r.bits,
            r.stream,
            r.curves,
            r.mean_n,
            r.mean_b,
            r.planted_accepted,
            r.planted_total,
            r.corrupted_rejected,
            r.corrupted_total,
            r.lattice_shortcuts,
            r.verified_solves_all_arms,
            r.mean_sunit_ops,
            r.mean_bare_mitm_ops,
            r.mean_rho_ops,
            r.mean_yield_ratio,
            comma
        );
    }
    let _ = writeln!(s, "    ]");
    let _ = writeln!(s, "  }},");

    // Module 3
    let _ = writeln!(s, "  \"module_3_idea_009\": {{");
    let _ = writeln!(
        s,
        "    \"total_ordinary_curves\": {},",
        m3.total_ordinary_curves
    );
    let _ = writeln!(s, "    \"total_ek_pairs\": {},", m3.total_ek_pairs);
    let _ = writeln!(
        s,
        "    \"total_points_checked\": {},",
        m3.total_points_checked
    );
    let _ = writeln!(
        s,
        "    \"total_trace_excluded\": {},",
        m3.total_trace_excluded
    );
    let _ = writeln!(
        s,
        "    \"total_commuting_endo_fixed\": {},",
        m3.total_commuting_endo_fixed
    );
    let _ = writeln!(
        s,
        "    \"total_public_distortion_transfers\": {},",
        m3.total_public_distortion_transfers
    );
    let _ = writeln!(
        s,
        "    \"total_pairs_tk_ntorsion_available\": {},",
        m3.total_pairs_tk_ntorsion_available
    );
    let _ = writeln!(s, "    \"ss_curves\": {},", m3.ss_curves);
    let _ = writeln!(
        s,
        "    \"ss_anticommuting_trace_zero_pass\": {},",
        m3.ss_anticommuting_trace_zero_pass
    );
    let _ = writeln!(
        s,
        "    \"ss_scalar_compat_pass\": {},",
        m3.ss_scalar_compat_pass
    );
    let _ = writeln!(s, "    \"pf_k3_curves\": {},", m3.pf_k3_curves);
    let _ = writeln!(
        s,
        "    \"pf_k3_tk_generator_verified\": {},",
        m3.pf_k3_tk_generator_verified
    );
    let _ = writeln!(
        s,
        "    \"pf_k3_oracle_transfer_and_descent_pass\": {},",
        m3.pf_k3_oracle_transfer_and_descent_pass
    );
    let _ = writeln!(
        s,
        "    \"pf_k3_corrupt_frob_rejected\": {},",
        m3.pf_k3_corrupt_frob_rejected
    );
    let _ = writeln!(
        s,
        "    \"pf_k3_public_distortion_transfers\": {},",
        m3.pf_k3_public_distortion_transfers
    );
    let _ = writeln!(s, "    \"rung_rows\": [");
    for (idx, r) in m3.rung_rows.iter().enumerate() {
        let comma = if idx + 1 < m3.rung_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "      {{\"bits\": {}, \"stream\": \"{}\", \"ordinary_curves\": {}, \"ek_pairs_checked\": {}, \"points_checked\": {}, \"trace_equals_k_mult_nonzero\": {}, \"commuting_endo_fixed_checks\": {}, \"public_distortion_transfers\": {}, \"pairs_with_tk_ntorsion_available\": {}}}{}",
            r.bits,
            r.stream,
            r.ordinary_curves,
            r.ek_pairs_checked,
            r.points_checked,
            r.trace_equals_k_mult_nonzero,
            r.commuting_endo_fixed_checks,
            r.public_distortion_transfers,
            r.pairs_with_tk_ntorsion_available,
            comma
        );
    }
    let _ = writeln!(s, "    ]");
    let _ = writeln!(s, "  }},");

    // Module 4
    let _ = writeln!(s, "  \"module_4_idea_011\": {{");
    let _ = writeln!(s, "    \"total_curves\": {},", m4.total_curves);
    let _ = writeln!(
        s,
        "    \"verified_elliptic_solves\": {},",
        m4.verified_elliptic_solves
    );
    let _ = writeln!(
        s,
        "    \"verified_fp_star_solves\": {},",
        m4.verified_fp_star_solves
    );
    let _ = writeln!(s, "    \"verified_rho_solves\": {},", m4.verified_rho_solves);
    let _ = writeln!(s, "    \"even_symmetry_ok\": {},", m4.even_symmetry_ok);
    let _ = writeln!(s, "    \"h_invariance_ok\": {},", m4.h_invariance_ok);
    let _ = writeln!(
        s,
        "    \"telescoping_bound_ok\": {},",
        m4.telescoping_bound_ok
    );
    let _ = writeln!(
        s,
        "    \"total_collisions_resolved\": {},",
        m4.total_collisions_resolved
    );
    let _ = writeln!(
        s,
        "    \"orbit_evals_fit\": {},",
        fmt_ols(&m4.orbit_evals_fit)
    );
    let _ = writeln!(
        s,
        "    \"period_ec_ops_fit\": {},",
        fmt_ols(&m4.period_ec_ops_fit)
    );
    let _ = writeln!(
        s,
        "    \"fp_star_ops_fit\": {},",
        fmt_ols(&m4.fp_star_ops_fit)
    );
    let _ = writeln!(s, "    \"rho_ops_fit\": {},", fmt_ols(&m4.rho_ops_fit));
    let _ = writeln!(
        s,
        "    \"mean_period_over_rho_18b\": {:.6},",
        m4.mean_period_over_rho_18b
    );
    let _ = writeln!(s, "    \"rung_rows\": [");
    for (idx, r) in m4.rung_rows.iter().enumerate() {
        let comma = if idx + 1 < m4.rung_rows.len() { "," } else { "" };
        let _ = writeln!(
            s,
            "      {{\"bits\": {}, \"stream\": \"{}\", \"curves\": {}, \"mean_n\": {:.2}, \"mean_chain_len\": {:.2}, \"verified_elliptic_solves\": {}, \"verified_fp_star_solves\": {}, \"verified_rho_solves\": {}, \"even_symmetry_ok\": {}, \"h_invariance_ok\": {}, \"telescoping_bound_ok\": {}, \"total_collisions_resolved\": {}, \"mean_orbit_evals\": {:.2}, \"mean_orbit_over_half_n\": {:.6}, \"mean_period_ec_ops\": {:.2}, \"mean_fp_star_ops\": {:.2}, \"mean_rho_ops\": {:.2}}}{}",
            r.bits,
            r.stream,
            r.curves,
            r.mean_n,
            r.mean_chain_len,
            r.verified_elliptic_solves,
            r.verified_fp_star_solves,
            r.verified_rho_solves,
            r.even_symmetry_ok,
            r.h_invariance_ok,
            r.telescoping_bound_ok,
            r.total_collisions_resolved,
            r.mean_orbit_evals,
            r.mean_orbit_over_half_n,
            r.mean_period_ec_ops,
            r.mean_fp_star_ops,
            r.mean_rho_ops,
            comma
        );
    }
    let _ = writeln!(s, "    ]");
    let _ = writeln!(s, "  }}");
    let _ = writeln!(s, "}}");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(PathBuf::from(&args[i + 1]));
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();
    let m1 = run_module_1();
    let m2 = run_module_2();
    let m3 = run_module_3();
    let m4 = run_module_4();
    let elapsed_s = t0.elapsed().as_secs_f64();
    let peak_rss_kb = read_peak_rss_kb();

    let json = render_json(&m1, &m2, &m3, &m4, elapsed_s, peak_rss_kb);
    if let Some(p) = out_path {
        if let Some(parent) = p.parent() {
            let _ = fs::create_dir_all(parent);
        }
        fs::write(&p, &json).expect("failed to write measurements JSON");
        eprintln!(
            "CORPUS-FINAL5-SCALAR-SUNIT-20261223 completed in {:.3}s (peak RSS {} KiB) -> {}",
            elapsed_s,
            peak_rss_kb,
            p.display()
        );
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::fp_ec::{
        Curve, Fp2, FpkCtx, Point, PointFp2, PointFpk, SplitMix64, fp_pow, is_prime_u64,
        pollard_rho_w16, primitive_root_mod_prime, sample_ordinary_prime_order_curve,
    };
    use super::mod1_scalar_power_pairing::{
        addition_chain_depth, cheon_n_minus_1_solve, find_cheon_divisor,
    };
    use super::mod2_miller_sunit::{MillerSlp, build_canonical_s_base};
    use super::mod4_elliptic_period::evaluate_elliptic_period_exact;

    #[test]
    fn test_cheon_n_minus_1_exact_and_wrong_z_rejected() {
        let mut rng = SplitMix64::new(0x1234_5678);
        let (curve, n, g) = loop {
            let (c, n, g) = sample_ordinary_prime_order_curve(&mut rng, 12);
            if find_cheon_divisor(n, 0.40, 0.60).is_some() {
                break (c, n, g);
            }
        };
        let d = find_cheon_divisor(n, 0.40, 0.60).unwrap();
        let x = rng.range_u64(2, n - 1);
        let q = curve.mul(g, x);
        let z = curve.mul(g, fp_pow(x, d, n));
        let (rec, _, _) = cheon_n_minus_1_solve(&curve, n, g, q, d, z);
        assert_eq!(rec, Some(x));
        let bad_z = curve.add(z, g);
        let (bad_rec, _, _) = cheon_n_minus_1_solve(&curve, n, g, q, d, bad_z);
        assert!(bad_rec.is_none());
        assert!(addition_chain_depth(d) >= 5);
    }

    #[test]
    fn test_weil_pairing_ordinary_degenerate_vs_supersingular_bilinear() {
        let mut rng = SplitMix64::new(0xABCD_EF01);
        let (ord_c, ord_n, ord_g) = sample_ordinary_prime_order_curve(&mut rng, 10);
        let q = ord_c.mul(ord_g, 17);
        assert_eq!(ord_c.weil_pairing_fp(ord_n, ord_g, q, &mut rng), 1);

        // Supersingular p = 227 == 3 mod 4, p + 1 = 228 = 12 * 19 -> N = 19
        let p = 227u64;
        assert!(is_prime_u64(p) && p % 4 == 3);
        let ss = Curve::new(p, 1, 0).unwrap();
        let n = 19u64;
        let g = loop {
            let r = ss.random_point(&mut rng);
            let pt = ss.mul(r, 12);
            if pt != Point::Inf && ss.mul(pt, n) == Point::Inf {
                break pt;
            }
        };
        let g2 = Curve::embed_fp2(g);
        let phi_g = ss.distortion_ss(g);
        let shifts: Vec<PointFp2> = (2..10)
            .map(|i| ss.add_fp2(ss.mul_fp2(g2, i), ss.mul_fp2(phi_g, i + 2)))
            .collect();
        let e1 = ss.weil_pairing_fp2(n, g2, phi_g, &shifts);
        assert_ne!(e1, Fp2::ONE);
        assert_eq!(e1.pow(n, p), Fp2::ONE);
        let e35 = ss.weil_pairing_fp2(
            n,
            Curve::embed_fp2(ss.mul(g, 3)),
            ss.distortion_ss(ss.mul(g, 5)),
            &shifts,
        );
        assert_eq!(e35, e1.pow(15, p));
    }

    #[test]
    fn test_miller_slp_planted_accept_and_corrupted_reject() {
        let mut rng = SplitMix64::new(0x0077_0077);
        let (curve, _n, _g) = sample_ordinary_prime_order_curve(&mut rng, 11);
        let fb = build_canonical_s_base(&curve, 10);
        let probes: Vec<Point> = (0..6).map(|_| curve.random_point(&mut rng)).collect();
        let terms = vec![(fb[0], 1), (fb[1], -1), (fb[2], 1)];
        let sum = curve.add(curve.sub(fb[0], fb[1]), fb[2]);
        let r = curve.neg(sum);
        let (slp, _) = MillerSlp::synthesize_principal(&curve, r, &terms);
        assert!(slp.verify_complete_divisor(&curve, r, &terms, &probes).0);
        // Corrupt multiplicity
        let bad_terms = vec![(fb[0], 2), (fb[1], -1), (fb[2], 1)];
        assert!(!slp.verify_complete_divisor(&curve, r, &bad_terms, &probes).0);
        // Corrupt pole
        let mut bad_slp = slp.clone();
        bad_slp.steps[0].w = curve.add(bad_slp.steps[0].w, fb[3]);
        assert!(!bad_slp.verify_complete_divisor(&curve, r, &terms, &probes).0);
    }

    #[test]
    fn test_fpk_trace_equals_k_mult_and_ss_distortion_trace_zero() {
        let mut rng = SplitMix64::new(0x0099_0099);
        let (curve, n, g) = sample_ordinary_prime_order_curve(&mut rng, 10);
        for &k in &[2usize, 3, 5] {
            let ctx = FpkCtx::new(curve.p, k);
            let r = curve.mul(g, 7);
            let tr = curve.trace_fpk(&ctx, &curve.embed_fpk(&ctx, r));
            let kr = curve.embed_fpk(&ctx, curve.mul(r, k as u64));
            assert_eq!(tr, kr);
            assert_ne!(tr, PointFpk::Inf);
        }
        // Supersingular distortion trace zero
        let ss = Curve::new(227, 1, 0).unwrap();
        let pt = ss.random_point(&mut rng);
        let phi = ss.distortion_ss(pt);
        let tr2 = ss.add_fp2(phi, ss.frob_fp2(phi));
        assert_eq!(tr2, PointFp2::Inf);
        let (rx, _) = pollard_rho_w16(&curve, n, g, curve.mul(g, 29), &mut rng);
        assert_eq!(rx, 29);
    }

    #[test]
    fn test_elliptic_period_even_symmetry_and_h_invariance() {
        let mut rng = SplitMix64::new(0x0111_0111);
        let (curve, n, g) = sample_ordinary_prime_order_curve(&mut rng, 10);
        let zeta = primitive_root_mod_prime(n);
        let h_size = if (n - 1).is_multiple_of(4) { 4 } else { 2 };
        let h_gen = fp_pow(zeta, (n - 1) / h_size, n);
        let q = curve.mul(g, 13);
        let (p1, oe, _) = evaluate_elliptic_period_exact(&curve, n, q, h_gen, h_size);
        let (p_neg, _, _) = evaluate_elliptic_period_exact(&curve, n, curve.neg(q), h_gen, h_size);
        let (p_shift, _, _) =
            evaluate_elliptic_period_exact(&curve, n, curve.mul(q, h_gen), h_gen, h_size);
        assert_eq!(oe, h_size / 2);
        assert_eq!(p1, p_neg);
        assert_eq!(p1, p_shift);
    }
}
