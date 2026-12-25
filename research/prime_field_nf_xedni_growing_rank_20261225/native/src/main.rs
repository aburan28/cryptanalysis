#![forbid(unsafe_code)]

mod bigint;
mod ec;
mod panel1;
mod panel2;
mod panel3;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

fn fmt_f64(v: f64) -> String {
    if !v.is_finite() {
        return "0.0".to_string();
    }
    format!("{v:.6}")
}

fn fmt_sci(v: f64) -> String {
    if !v.is_finite() {
        return "0.0".to_string();
    }
    format!("{v:.6e}")
}

fn build_json(
    p1: &panel1::Panel1Result,
    p2: &panel2::Panel2Result,
    p3: &panel3::Panel3Result,
    elapsed_s: f64,
) -> String {
    let falsifier_triggered =
        p1.falsifier_triggered || p2.falsifier_triggered || p3.falsifier_triggered;

    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    s.push_str("  \"experiment\": \"NF-XEDNI-GROWING-RANK-20261225\",\n");
    s.push_str("  \"atlas_leads\": [\"LEAD-TRF-global-lift-small-height\", \"LEAD-ICP-char0-lifting-xedni-smoothness\"],\n");
    s.push_str("  \"predecessors\": [\"cryptanalysis#3272\", \"cryptanalysis#3392\"],\n");
    s.push_str(&format!("  \"elapsed_s\": {},\n", fmt_f64(elapsed_s)));
    s.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    s.push_str(&format!(
        "  \"panel1_falsifier\": {},\n",
        p1.falsifier_triggered
    ));
    s.push_str(&format!(
        "  \"panel2_falsifier\": {},\n",
        p2.falsifier_triggered
    ));
    s.push_str(&format!(
        "  \"panel3_falsifier\": {},\n",
        p3.falsifier_triggered
    ));

    // Headline Panel 1 metrics
    s.push_str(&format!("  \"panel1_total_lifts\": {},\n", p1.total_lifts));
    s.push_str(&format!(
        "  \"panel1_planted_trials\": {},\n",
        p1.planted_trials
    ));
    s.push_str(&format!(
        "  \"panel1_planted_detected\": {},\n",
        p1.planted_detected
    ));
    s.push_str(&format!(
        "  \"panel1_planted_detection_rate\": {},\n",
        fmt_f64(p1.planted_detection_rate)
    ));
    s.push_str(&format!(
        "  \"panel1_blind_trials_total\": {},\n",
        p1.blind_trials_total
    ));
    s.push_str(&format!(
        "  \"panel1_blind_global_ek_hits_total\": {},\n",
        p1.blind_global_ek_hits_total
    ));
    s.push_str(&format!(
        "  \"panel1_blind_modp_nontriv_hits_total\": {},\n",
        p1.blind_modp_nontriv_hits_total
    ));
    s.push_str(&format!(
        "  \"panel1_max_blind_z\": {},\n",
        fmt_f64(p1.max_blind_z)
    ));
    s.push_str(&format!(
        "  \"panel1_min_rel_slope_over_f\": {},\n",
        fmt_f64(p1.min_rel_slope_over_f)
    ));
    s.push_str(&format!(
        "  \"panel1_max_rel_slope_over_f\": {},\n",
        fmt_f64(p1.max_rel_slope_over_f)
    ));

    // Headline Panel 2 metrics
    s.push_str(&format!(
        "  \"panel2_total_honest_trials\": {},\n",
        p2.total_honest_trials
    ));
    s.push_str(&format!(
        "  \"panel2_planted_trials\": {},\n",
        p2.planted_trials
    ));
    s.push_str(&format!(
        "  \"panel2_planted_detected\": {},\n",
        p2.planted_detected
    ));
    s.push_str(&format!(
        "  \"panel2_planted_detection_rate\": {},\n",
        fmt_f64(p2.planted_detection_rate)
    ));
    s.push_str(&format!(
        "  \"panel2_blind_r10_r12_cubic_fits\": {},\n",
        p2.blind_r10_r12_cubic_fits
    ));
    s.push_str(&format!(
        "  \"panel2_blind_r10_r12_total\": {},\n",
        p2.blind_r10_r12_total
    ));
    s.push_str(&format!(
        "  \"panel2_r9_mean_rho_raw\": {},\n",
        fmt_f64(p2.r9_mean_rho_raw)
    ));
    s.push_str(&format!(
        "  \"panel2_r9_mean_rho_t3\": {},\n",
        fmt_f64(p2.r9_mean_rho_t3)
    ));
    s.push_str(&format!(
        "  \"panel2_rho_total_solves\": {},\n",
        p2.rho_total_solves
    ));
    s.push_str(&format!(
        "  \"panel2_rho_total_verified\": {},\n",
        p2.rho_total_verified
    ));
    s.push_str(&format!(
        "  \"panel2_rho_aa_max_drift\": {},\n",
        p2.rho_aa_max_drift
    ));
    s.push_str(&format!(
        "  \"panel2_min_xedni_vs_rho_ops30\": {},\n",
        fmt_f64(p2.min_xedni_vs_rho_ops30)
    ));
    s.push_str(&format!(
        "  \"panel2_max_nontriv_z_b_ge_10\": {},\n",
        fmt_f64(p2.max_nontriv_z_b_ge_10)
    ));

    // Headline Panel 3 metrics
    s.push_str(&format!("  \"panel3_target_bits\": {},\n", p3.target_bits));
    s.push_str(&format!("  \"panel3_mazur_t\": {},\n", p3.mazur_t));
    s.push_str(&format!("  \"panel3_s_star_256\": {},\n", p3.s_star_256));
    s.push_str(&format!(
        "  \"panel3_s32_weierstrass_overdet\": {},\n",
        p3.s32_weierstrass_overdet
    ));
    s.push_str(&format!(
        "  \"panel3_s32_cubic_overdet\": {},\n",
        p3.s32_cubic_overdet
    ));
    s.push_str(&format!(
        "  \"panel3_s32_r_min\": {},\n",
        fmt_f64(p3.s32_r_min)
    ));
    s.push_str(&format!(
        "  \"panel3_s9_r_min\": {},\n",
        fmt_sci(p3.s9_r_min)
    ));
    s.push_str(&format!(
        "  \"panel3_r2_margin_bits\": {},\n",
        fmt_f64(p3.r2_margin_bits)
    ));
    s.push_str(&format!(
        "  \"panel3_r6_margin_bits\": {},\n",
        fmt_f64(p3.r6_margin_bits)
    ));
    s.push_str(&format!(
        "  \"panel3_r7_margin_bits\": {},\n",
        fmt_f64(p3.r7_margin_bits)
    ));
    s.push_str(&format!(
        "  \"panel3_r9_margin_bits\": {},\n",
        fmt_f64(p3.r9_margin_bits)
    ));
    s.push_str(&format!(
        "  \"panel3_r32_margin_bits\": {},\n",
        fmt_f64(p3.r32_margin_bits)
    ));
    s.push_str(&format!(
        "  \"panel3_min_petsche_gap_r_ge_7\": {},\n",
        fmt_sci(p3.min_petsche_gap_r_ge_7)
    ));

    // Panel 1 strata array
    s.push_str("  \"panel1_strata\": [\n");
    for (i, st) in p1.strata.iter().enumerate() {
        let comma = if i + 1 < p1.strata.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"field_id\": \"{}\", \"degree\": {}, \"inertia_f\": {}, \"theory_abs_slope\": {}, \"theory_rel_slope\": {}, \"measured_abs_slope\": {}, \"measured_rel_slope\": {}, \"measured_coord_bits_slope\": {}, \"rel_slope_over_f\": {}, \"lift_count\": {}, \"blind_trials\": {}, \"blind_global_ek_hits\": {}, \"blind_modp_nontriv_hits\": {}, \"blind_expected_generic_hits\": {}, \"blind_z_score\": {}}}{comma}\n",
            st.field_id,
            st.degree,
            st.inertia_f,
            fmt_f64(st.theory_abs_slope),
            fmt_f64(st.theory_rel_slope),
            fmt_f64(st.measured_abs_slope),
            fmt_f64(st.measured_rel_slope),
            fmt_f64(st.measured_coord_bits_slope),
            fmt_f64(st.rel_slope_over_f),
            st.lift_count,
            st.blind_trials,
            st.blind_global_ek_hits,
            st.blind_modp_nontriv_hits,
            fmt_f64(st.blind_expected_generic_hits),
            fmt_f64(st.blind_z_score),
        ));
    }
    s.push_str("  ],\n");

    // Panel 1 cell rows
    s.push_str("  \"panel1_cells\": [\n");
    for (i, c) in p1.cells.iter().enumerate() {
        let comma = if i + 1 < p1.cells.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"field_id\": \"{}\", \"degree\": {}, \"inertia_f\": {}, \"bits\": {}, \"mean_log_p\": {}, \"mean_h_abs\": {}, \"mean_h_rel\": {}, \"mean_coord_bits\": {}, \"lifts\": {}}}{comma}\n",
            c.field_id,
            c.degree,
            c.inertia_f,
            c.bits,
            fmt_f64(c.mean_log_p),
            fmt_f64(c.mean_h_abs),
            fmt_f64(c.mean_h_rel),
            fmt_f64(c.mean_coord_bits),
            c.lifts,
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 planted rows
    s.push_str("  \"panel2_planted\": [\n");
    for (i, pr) in p2.planted_rows.iter().enumerate() {
        let comma = if i + 1 < p2.planted_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"r\": {}, \"trials\": {}, \"cubic_rank_drop_detected\": {}, \"dep_detected\": {}, \"max_abs_coeff_found\": {}}}{comma}\n",
            pr.r, pr.trials, pr.cubic_rank_drop_detected, pr.dep_detected, pr.max_abs_coeff_found,
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 rho rows
    s.push_str("  \"panel2_rho\": [\n");
    for (i, rr) in p2.rho_rows.iter().enumerate() {
        let comma = if i + 1 < p2.rho_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"targets\": {}, \"verified\": {}, \"aa_max_drift\": {}, \"mean_ops30\": {}}}{comma}\n",
            rr.bits, rr.targets, rr.verified, rr.aa_max_drift, fmt_f64(rr.mean_ops30),
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 cell rows
    s.push_str("  \"panel2_cells\": [\n");
    for (i, c) in p2.cells.iter().enumerate() {
        let comma = if i + 1 < p2.cells.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"r\": {}, \"mask_mode\": \"{}\", \"trials\": {}, \"cubic_fits_succeeded\": {}, \"mean_log_abs_delta\": {}, \"mean_h_over_log_delta\": {}, \"mean_rho_raw\": {}, \"mean_rho_t3\": {}, \"global_eq_hits\": {}, \"modp_nontriv_hits\": {}, \"expected_generic_modp_hits\": {}, \"xedni_mean_e2e_ops30\": {}, \"rho_mean_ops30\": {}, \"xedni_over_rho_ops30\": {}}}{comma}\n",
            c.bits,
            c.r,
            c.mask_mode,
            c.trials,
            c.cubic_fits_succeeded,
            fmt_f64(c.mean_log_abs_delta),
            fmt_f64(c.mean_h_over_log_delta),
            fmt_f64(c.mean_rho_raw),
            fmt_f64(c.mean_rho_t3),
            c.global_eq_hits,
            c.modp_nontriv_hits,
            fmt_f64(c.expected_generic_modp_hits),
            fmt_f64(c.xedni_mean_e2e_ops30),
            fmt_f64(c.rho_mean_ops30),
            fmt_f64(c.xedni_over_rho_ops30),
        ));
    }
    s.push_str("  ],\n");

    // Panel 3 rows (r = 2..32)
    s.push_str("  \"panel3_rows\": [\n");
    for (i, row) in p3.rows.iter().enumerate() {
        let comma = if i + 1 < p3.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"r\": {}, \"rho_used\": {}, \"log2_c_sharp_t16\": {}, \"margin_sharp_t16_bits\": {}, \"margin_lean_t16_bits\": {}, \"ss_sqrt_r_min\": {}, \"ss_r_min\": {}, \"ss_log2_r_min\": {}, \"ss_u128_floor_b\": {}, \"ss_u128_ceil_b\": {}, \"weierstrass_overdet\": {}, \"plane_cubic_overdet\": {}, \"petsche_sigma1_c\": {}, \"req_lang_c_est\": {}, \"petsche_gap_factor\": {}}}{comma}\n",
            row.r,
            fmt_f64(row.rho_used),
            fmt_f64(row.log2_c_sharp_t16),
            fmt_f64(row.margin_sharp_t16_bits),
            fmt_f64(row.margin_lean_t16_bits),
            fmt_sci(row.ss_sqrt_r_min),
            fmt_sci(row.ss_r_min),
            fmt_f64(row.ss_log2_r_min),
            row.ss_u128_floor_b,
            row.ss_u128_ceil_b,
            row.weierstrass_overdet,
            row.plane_cubic_overdet,
            fmt_sci(row.petsche_sigma1_c),
            fmt_sci(row.req_lang_c_est),
            fmt_sci(row.petsche_gap_factor),
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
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
    let p1 = panel1::run_panel1();
    let p2 = panel2::run_panel2(&p1.used_primes);
    let p3 = panel3::run_panel3();
    let elapsed_s = t0.elapsed().as_secs_f64();

    let json = build_json(&p1, &p2, &p3, elapsed_s);
    if let Some(path) = out_path {
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent).expect("create output dir");
        }
        fs::write(&path, &json).expect("write measurements.json");
        eprintln!(
            "NF-XEDNI-GROWING-RANK-20261225 completed in {elapsed_s:.3}s -> {} (falsifier={})",
            path.display(),
            p1.falsifier_triggered || p2.falsifier_triggered || p3.falsifier_triggered
        );
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bigint::{exact_integer_nullspace, BigInt, BigRat};
    use crate::ec::{
        find_prime_order_curve, solve_pollard_rho_w16, LongWeierstrassQ, OpCounter, PointFp,
        PointQ, SplitMix64,
    };
    use crate::panel1::{fit_weierstrass_k, NfElem, NfKind};

    #[test]
    fn bigint_div_rem_and_gcd_exact() {
        let a = BigInt::from_i128(1_234_567_890_123_456_789_012_345_678_901i128);
        let b = BigInt::from_i128(987_654_321_098_765i128);
        let (q, r) = a.div_rem(&b);
        assert_eq!(&(&q * &b) + &r, a);
        assert!(r.abs() < b.abs());
        let g = BigInt::gcd(&BigInt::from_i64(462), &BigInt::from_i64(1071));
        assert_eq!(g, BigInt::from_i64(21));
    }

    #[test]
    fn bigrat_nullspace_exact() {
        // 2x3 matrix with known kernel (-1, 2, -1)
        let mat = vec![
            vec![BigInt::from_i64(1), BigInt::from_i64(1), BigInt::from_i64(1)],
            vec![BigInt::from_i64(1), BigInt::from_i64(2), BigInt::from_i64(3)],
        ];
        let (rank, basis) = exact_integer_nullspace(&mat);
        assert_eq!(rank, 2);
        assert_eq!(basis.len(), 1);
        let v = &basis[0];
        for row in &mat {
            let mut sum = BigInt::zero();
            for (a, b) in row.iter().zip(v.iter()) {
                sum = sum + (a * b);
            }
            assert!(sum.is_zero());
        }
    }

    #[test]
    fn nf_elem_inv_all_four_fields() {
        for &kind in &NfKind::ALL {
            let x = NfElem::from_i128_array(kind, [3, -2, if kind.degree() == 3 { 1 } else { 0 }]);
            let inv = x.inv().expect("invertible");
            assert_eq!(x.mul(&inv), NfElem::one(kind));
        }
    }

    #[test]
    fn nf_lll_lift_preserves_residue_split_and_inert() {
        for &kind in &NfKind::ALL {
            for &f in &[1usize, 2usize] {
                let mut p = 1009u64;
                while !(ec::is_prime_u64(p) && kind.prime_matches(p, f)) {
                    p += 2;
                }
                let basis = kind.reduced_ideal_basis(p, f);
                if f == 1 {
                    let root = kind.split_root(p).unwrap();
                    let lifted = kind.lll_lift_coset([321, 0, 0], &basis);
                    assert_eq!(kind.reduce_f1(&lifted, p, root), 321);
                    assert!(kind.h_abs_integer(&lifted) < (p as f64).ln());
                } else {
                    let lifted = kind.lll_lift_coset([321, 456, 0], &basis);
                    let red = kind.reduce_f2(&lifted, p);
                    assert_eq!((red.a0, red.a1), (321, 456));
                }
            }
        }
    }

    #[test]
    fn nf_weierstrass_fit_m3_exact() {
        let kind = NfKind::QCbrt2;
        let p1 = (
            NfElem::from_i128_array(kind, [1, 0, 0]),
            NfElem::from_i128_array(kind, [2, 1, 0]),
        );
        let p2 = (
            NfElem::from_i128_array(kind, [-1, 1, 0]),
            NfElem::from_i128_array(kind, [0, 2, 0]),
        );
        let p3 = (
            NfElem::from_i128_array(kind, [2, -1, 1]),
            NfElem::from_i128_array(kind, [3, 0, 1]),
        );
        let c = fit_weierstrass_k(kind, &[p1.clone(), p2.clone(), p3.clone()]).unwrap();
        assert!(c.is_on_curve(&panel1::PointK::Aff(p1.0, p1.1)));
        assert!(c.is_on_curve(&panel1::PointK::Aff(p2.0, p2.1)));
        assert!(c.is_on_curve(&panel1::PointK::Aff(p3.0, p3.1)));
    }

    #[test]
    fn pollard_rho_w16_exact_and_deterministic() {
        let mut rng = SplitMix64::new(12345);
        let curve = find_prime_order_curve(10, &mut rng, |_| true, &[]);
        let mut dummy = OpCounter::default();
        let g = PointFp::Aff(curve.gen.0, curve.gen.1);
        let k_true = 77 % curve.order;
        let q = curve.mul(k_true, g, &mut dummy);
        let (k1, c1, ok1) = solve_pollard_rho_w16(&curve, q, 999);
        let (k2, c2, ok2) = solve_pollard_rho_w16(&curve, q, 999);
        assert!(ok1 && ok2);
        assert_eq!(k1, k_true);
        assert_eq!(k2, k_true);
        assert_eq!(c1.ops30(), c2.ops30());
    }

    #[test]
    fn panel3_reproduces_closure_note_and_s32_bracket() {
        let res = panel3::run_panel3();
        assert!(!res.falsifier_triggered);
        assert!((res.r2_margin_bits - 114.8).abs() < 0.2);
        assert!((res.r6_margin_bits - 18.1).abs() < 0.2);
        assert!((res.r7_margin_bits - (-27.8)).abs() < 0.2);
        assert!((res.r9_margin_bits - (-149.5)).abs() < 0.2);
        assert!(res.min_petsche_gap_r_ge_7 > 1e13);
        assert_eq!(res.s32_weierstrass_overdet, 27);
        assert_eq!(res.s32_cubic_overdet, 23);
        let r32 = &res.rows[32 - 2];
        assert_eq!(r32.ss_u128_floor_b, 6);
        assert_eq!(r32.ss_u128_ceil_b, 7);
    }

    #[test]
    fn eq_discriminant_nonzero_on_smooth_curve() {
        // y^2 = x^3 + 17 -> Delta = -16 * 27 * 289 = -124848
        let c = LongWeierstrassQ {
            a1: BigRat::zero(),
            a2: BigRat::zero(),
            a3: BigRat::zero(),
            a4: BigRat::zero(),
            a6: BigRat::from_i64(17),
        };
        assert_eq!(c.discriminant(), BigRat::from_i64(-124_848));
        assert!(c.is_on_curve(&PointQ::Aff(BigRat::from_i64(-2), BigRat::from_i64(3))));
    }
}
