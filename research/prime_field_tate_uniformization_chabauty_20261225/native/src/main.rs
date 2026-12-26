#![forbid(unsafe_code)]

mod math;
mod panel1;
mod panel2;
mod panel3;

use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;
use std::time::Instant;

use math::SeedsConfig;

fn format_json(p1: &panel1::Panel1Report, p2: &panel2::Panel2Report, p3: &panel3::Panel3Report, wall_s: f64) -> String {
    let mut s = String::with_capacity(65536);
    writeln!(s, "{{").unwrap();
    writeln!(s, "  \"study_id\": \"PRIME-TATE-UNIFORMIZATION-CHABAUTY-20261225\",").unwrap();
    writeln!(s, "  \"wall_s\": {:.6},", wall_s).unwrap();

    // Panel 1 Summary
    writeln!(s, "  \"panel1_summary\": {{").unwrap();
    writeln!(s, "    \"nodal_primes\": {},", p1.nodal_rows.len()).unwrap();
    writeln!(s, "    \"total_nodal_pairs\": {},", p1.total_nodal_pairs).unwrap();
    writeln!(s, "    \"total_nodal_hom_matches\": {},", p1.total_nodal_hom_matches).unwrap();
    writeln!(s, "    \"total_nodal_solves\": {},", p1.total_nodal_solves).unwrap();
    writeln!(s, "    \"total_nodal_verified\": {},", p1.total_nodal_verified).unwrap();
    writeln!(s, "    \"total_cusp_pairs\": {},", p1.total_cusp_pairs).unwrap();
    writeln!(s, "    \"total_cusp_hom_matches\": {},", p1.total_cusp_hom_matches).unwrap();
    writeln!(s, "    \"total_cusp_solves\": {},", p1.total_cusp_solves).unwrap();
    writeln!(s, "    \"total_cusp_verified\": {},", p1.total_cusp_verified).unwrap();
    writeln!(s, "    \"tate_instances\": {},", p1.tate_rows.len()).unwrap();
    writeln!(s, "    \"total_tate_solves\": {},", p1.total_tate_solves).unwrap();
    writeln!(s, "    \"total_tate_verified\": {},", p1.total_tate_verified).unwrap();
    let max_bits_ratio = p1
        .nodal_rows
        .last()
        .map(|r| r.total_trials_over_sqrt_r)
        .unwrap_or(0.0);
    writeln!(s, "    \"nodal_28b_trials_over_sqrt_r\": {:.6}", max_bits_ratio).unwrap();
    writeln!(s, "  }},").unwrap();

    // Panel 1 Rows
    writeln!(s, "  \"panel1_nodal_rows\": [").unwrap();
    for (i, r) in p1.nodal_rows.iter().enumerate() {
        let comma = if i + 1 < p1.nodal_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"bits\": {}, \"p\": {}, \"r\": {}, \"c\": {}, \"hom_pairs\": {}, \"hom_matches\": {}, \"fb_size\": {}, \"relation_trials\": {}, \"avg_indiv_trials\": {:.3}, \"total_trials_over_sqrt_r\": {:.6}, \"dlp_solves\": {}, \"dlp_verified\": {}}}{}",
            r.bits, r.p, r.r, r.c, r.hom_pairs, r.hom_matches, r.fb_size, r.relation_trials, r.avg_indiv_trials, r.total_trials_over_sqrt_r, r.dlp_solves, r.dlp_verified, comma
        ).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel1_cuspidal_rows\": [").unwrap();
    for (i, r) in p1.cuspidal_rows.iter().enumerate() {
        let comma = if i + 1 < p1.cuspidal_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"bits\": {}, \"p\": {}, \"hom_pairs\": {}, \"hom_matches\": {}, \"dlp_solves\": {}, \"dlp_verified\": {}}}{}",
            r.bits, r.p, r.hom_pairs, r.hom_matches, r.dlp_solves, r.dlp_verified, comma
        ).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel1_tate_rows\": [").unwrap();
    for (i, r) in p1.tate_rows.iter().enumerate() {
        let comma = if i + 1 < p1.tate_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"p\": {}, \"k\": {}, \"c_q\": {}, \"vp_disc\": {}, \"vp_j\": {}, \"on_curve_verified\": {}, \"group_law_matches_tate\": {}, \"dlp_solves\": {}, \"dlp_verified\": {}}}{}",
            r.p, r.k, r.c_q, r.vp_disc, r.vp_j, r.on_curve_verified, r.group_law_matches_tate, r.dlp_solves, r.dlp_verified, comma
        ).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    // Panel 2 Summary
    writeln!(s, "  \"panel2_summary\": {{").unwrap();
    writeln!(s, "    \"total_curves\": {},", p2.total_curves).unwrap();
    writeln!(s, "    \"all_good_reduction_vp_delta_0\": {},", p2.all_good_reduction_vp_delta_0).unwrap();
    writeln!(s, "    \"all_vp_j_nonneg\": {},", p2.all_vp_j_nonneg).unwrap();
    writeln!(s, "    \"all_gcd_n_p_pm1_eq_1\": {},", p2.all_gcd_n_p_pm1_eq_1).unwrap();
    writeln!(s, "    \"total_defect_pairs\": {},", p2.total_defect_pairs).unwrap();
    writeln!(s, "    \"total_defect_eq_one\": {},", p2.total_defect_eq_one).unwrap();
    writeln!(s, "    \"defect_hom_rate\": {:.8},", p2.total_defect_eq_one as f64 / p2.total_defect_pairs as f64).unwrap();
    writeln!(s, "    \"mean_defect_chi2_16bin\": {:.6},", p2.mean_defect_chi2).unwrap();
    writeln!(s, "    \"mean_smooth_z\": {:.6},", p2.mean_smooth_z).unwrap();
    writeln!(s, "    \"max_abs_smooth_z\": {:.6},", p2.max_abs_smooth_z).unwrap();
    writeln!(s, "    \"mean_phi_k_mi_bits\": {:.6},", p2.mean_phi_k_mi_bits).unwrap();
    writeln!(s, "    \"mean_phi_k_null_mi_bits\": {:.6},", p2.mean_phi_k_null_mi_bits).unwrap();
    writeln!(s, "    \"mean_phi_k_mi_z\": {:.6},", p2.mean_phi_k_mi_z).unwrap();
    writeln!(s, "    \"all_tseries_verified\": {},", p2.all_tseries_verified).unwrap();
    let deg_str: Vec<String> = p2.mean_t_deg_schedule.iter().map(|v| format!("{:.2}", v)).collect();
    writeln!(s, "    \"mean_t_deg_schedule\": [{}]", deg_str.join(", ")).unwrap();
    writeln!(s, "  }},").unwrap();

    writeln!(s, "  \"panel2_rows\": [").unwrap();
    for (i, r) in p2.rows.iter().enumerate() {
        let comma = if i + 1 < p2.rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n_order\": {}, \"ap\": {}, \"gcd_n_p_pm1\": {}, \"vp_delta\": {}, \"vp_j\": {}, \"vt_delta_nodal_family\": {}, \"vtau_j_family\": {}, \"defect_pairs\": {}, \"defect_eq_one_count\": {}, \"defect_chi2_16bin\": {:.4}, \"defect_smooth_rate\": {:.6}, \"uniform_smooth_rate\": {:.6}, \"smooth_z_score\": {:.4}, \"phi_k_mi_bits\": {:.6}, \"phi_k_null_mi_bits\": {:.6}, \"phi_k_mi_z\": {:.4}, \"tseries_depths_verified\": {}, \"t_num_deg_k2\": {}, \"t_num_deg_k4\": {}, \"t_num_deg_k8\": {}}}{}",
            r.bits, r.p, r.a, r.b, r.n_order, r.ap, r.gcd_n_p_pm1, r.vp_delta, r.vp_j, r.vt_delta_nodal_family, r.vtau_j_family, r.defect_pairs, r.defect_eq_one_count, r.defect_chi2_16bin, r.defect_smooth_rate, r.uniform_smooth_rate, r.smooth_z_score, r.phi_k_mi_bits, r.phi_k_null_mi_bits, r.phi_k_mi_z, r.tseries_depths_verified, r.t_num_deg_k2, r.t_num_deg_k4, r.t_num_deg_k8, comma
        ).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    // Panel 3 Summary
    writeln!(s, "  \"panel3_summary\": {{").unwrap();
    writeln!(s, "    \"total_kedlaya\": {},", p3.total_kedlaya).unwrap();
    writeln!(s, "    \"total_kedlaya_ok\": {},", p3.total_kedlaya_ok).unwrap();
    writeln!(s, "    \"total_37a1_evals\": {},", p3.total_37a1_evals).unwrap();
    writeln!(s, "    \"total_37a1_quad_ok\": {},", p3.total_37a1_quad_ok).unwrap();
    writeln!(s, "    \"total_anomalous_solves\": {},", p3.total_anomalous_solves).unwrap();
    writeln!(s, "    \"total_anomalous_verified\": {},", p3.total_anomalous_verified).unwrap();
    writeln!(s, "    \"target_curves\": {},", p3.target_rows.len()).unwrap();
    writeln!(s, "    \"total_teich_evals\": {},", p3.total_teich_evals).unwrap();
    writeln!(s, "    \"total_teich_hp_zero\": {},", p3.total_teich_hp_zero).unwrap();
    writeln!(s, "    \"total_teich_i2_zero\": {},", p3.total_teich_i2_zero).unwrap();
    writeln!(s, "    \"mean_rand_r2_k\": {:.6},", p3.mean_rand_r2_k).unwrap();
    writeln!(s, "    \"mean_rand_r2_k2\": {:.6},", p3.mean_rand_r2_k2).unwrap();
    writeln!(s, "    \"mean_rand_mi_z\": {:.6},", p3.mean_rand_mi_z).unwrap();
    writeln!(s, "    \"mean_det_r2_k\": {:.6},", p3.mean_det_r2_k).unwrap();
    writeln!(s, "    \"mean_det_r2_k2\": {:.6},", p3.mean_det_r2_k2).unwrap();
    writeln!(s, "    \"mean_det_i2_r2_k2\": {:.6},", p3.mean_det_i2_r2_k2).unwrap();
    writeln!(s, "    \"mean_det_mi_z\": {:.6},", p3.mean_det_mi_z).unwrap();
    writeln!(s, "    \"total_coset_ok\": {},", p3.total_coset_ok).unwrap();
    writeln!(s, "    \"total_coset_checks\": {}", p3.total_coset_checks).unwrap();
    writeln!(s, "  }},").unwrap();

    writeln!(s, "  \"panel3_global_37a1_rows\": [").unwrap();
    for (i, r) in p3.global_rows.iter().enumerate() {
        let comma = if i + 1 < p3.global_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"p\": {}, \"k\": {}, \"ap\": {}, \"n_p\": {}, \"kedlaya_tr_det_ok\": {}, \"c2_mod_pk\": \"{}\", \"hp_p0_mod_pkm1\": \"{}\", \"m_tested\": {}, \"quad_matches\": {}, \"m2_recovered\": {}}}{}",
            r.p, r.k, r.ap, r.n_p, r.kedlaya_tr_det_ok, r.c2_mod_pk, r.hp_p0_mod_pkm1, r.m_tested, r.quad_matches, r.m2_recovered, comma
        ).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel3_anomalous_rows\": [").unwrap();
    for (i, r) in p3.anomalous_rows.iter().enumerate() {
        let comma = if i + 1 < p3.anomalous_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"bits\": {}, \"p\": {}, \"disc_cm\": {}, \"dlp_solves\": {}, \"dlp_verified\": {}}}{}",
            r.bits, r.p, r.disc_cm, r.dlp_solves, r.dlp_verified, comma
        ).unwrap();
    }
    writeln!(s, "  ],").unwrap();

    writeln!(s, "  \"panel3_target_rows\": [").unwrap();
    for (i, r) in p3.target_rows.iter().enumerate() {
        let comma = if i + 1 < p3.target_rows.len() { "," } else { "" };
        writeln!(
            s,
            "    {{\"bits\": {}, \"family\": \"{}\", \"p\": {}, \"n_order\": {}, \"teich_tested\": {}, \"teich_ntorsion_ok\": {}, \"teich_hp_zero\": {}, \"teich_i2_zero\": {}, \"rand_r2_k\": {:.6}, \"rand_r2_k2\": {:.6}, \"rand_mi_bits\": {:.6}, \"rand_mi_z\": {:.4}, \"det_r2_k\": {:.6}, \"det_r2_k2\": {:.6}, \"det_mi_bits\": {:.6}, \"det_mi_z\": {:.4}, \"det_i2_r2_k2\": {:.6}, \"coset_invariance_ok\": {}, \"coset_invariance_total\": {}}}{}",
            r.bits, r.family, r.p, r.n_order, r.teich_tested, r.teich_ntorsion_ok, r.teich_hp_zero, r.teich_i2_zero, r.rand_r2_k, r.rand_r2_k2, r.rand_mi_bits, r.rand_mi_z, r.det_r2_k, r.det_r2_k2, r.det_mi_bits, r.det_mi_z, r.det_i2_r2_k2, r.coset_invariance_ok, r.coset_invariance_total, comma
        ).unwrap();
    }
    writeln!(s, "  ]").unwrap();
    writeln!(s, "}}").unwrap();
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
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
            _ => {
                i += 1;
            }
        }
    }
    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("Usage: prime_tate_chabauty --seeds <SEEDS.json> --out <results.json>");
        std::process::exit(2);
    }

    let t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::parse(&seeds_text);

    let p1 = panel1::run_panel1(&cfg);
    let p2 = panel2::run_panel2(&cfg);
    let p3 = panel3::run_panel3(&cfg);
    let wall_s = t0.elapsed().as_secs_f64();

    let json = format_json(&p1, &p2, &p3, wall_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results.json");

    println!(
        "Wave 57A complete in {:.3}s | P1 nodal {}/{} cusp {}/{} tate {}/{} | P2 curves={} defect_pairs={} smooth_z={:+.3} deg(k=8)={:.1} | P3 37a1 {}/{} anom {}/{} teich_zero={}/{} det_R2={:.4} coset={}/{}",
        wall_s,
        p1.total_nodal_verified, p1.total_nodal_solves,
        p1.total_cusp_verified, p1.total_cusp_solves,
        p1.total_tate_verified, p1.total_tate_solves,
        p2.total_curves, p2.total_defect_pairs, p2.mean_smooth_z,
        p2.mean_t_deg_schedule.last().copied().unwrap_or(0.0),
        p3.total_37a1_quad_ok, p3.total_37a1_evals,
        p3.total_anomalous_verified, p3.total_anomalous_solves,
        p3.total_teich_hp_zero, p3.total_teich_evals,
        p3.mean_det_r2_k,
        p3.total_coset_ok, p3.total_coset_checks,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::{inv_mod_u128, mul_mod_u128, pow_mod_u128, pow_u128, CurveFp, CurveZpk, PointFp};
    use crate::panel1::{log_p_one_plus_pz, CuspidalCurve, NodalCurve, TateCurveZpk};
    use crate::panel3::{kedlaya_frobenius_c2, teichmuller_lift, FormalGroupZpk};

    #[test]
    fn test_nodal_and_cuspidal_isomorphisms() {
        let p = 65537u64;
        let nodal = NodalCurve::new(p, 123);
        let u1 = 4567u64;
        let u2 = 8910u64;
        let p1 = nodal.phi_inv(u1);
        let p2 = nodal.phi_inv(u2);
        assert!(nodal.is_on_ns(p1) && nodal.is_on_ns(p2));
        assert_eq!(nodal.phi(p1), u1);
        assert_eq!(nodal.phi(nodal.add(p1, p2)), math::mul_mod_u64(u1, u2, p));
        assert_eq!(nodal.phi(nodal.mul(77, p1)), math::pow_mod_u64(u1, 77, p));

        let cusp = CuspidalCurve::new(p);
        let c1 = cusp.psi_inv(314);
        let c2 = cusp.psi_inv(1592);
        assert_eq!(cusp.psi(cusp.add(c1, c2)), math::add_mod_u64(314, 1592, p));
        assert_eq!(cusp.psi(cusp.mul(55, c1)), math::mul_mod_u64(55, 314, p));
    }

    #[test]
    fn test_tate_curve_and_hensel_log_p() {
        let p = 29u64;
        let k = 6u32;
        let tate = TateCurveZpk::new(p, k, 5);
        let u0 = 3u128 + (p as u128) * 4;
        let (x0, y0) = tate.eval_tate(u0);
        assert!(tate.is_on_curve(x0, y0));
        let m_secret = 12345u64;
        let (xq, yq) = tate.mul_point(m_secret, x0, y0);
        assert!(tate.is_on_curve(xq, yq));
        let u0_rec = tate.invert_tate(x0, y0);
        let uq_rec = tate.invert_tate(xq, yq);
        assert_eq!(u0_rec, u0 % tate.m);
        let m_sub = pow_u128(p as u128, k - 1);
        let l0 = log_p_one_plus_pz(pow_mod_u128(u0_rec, (p - 1) as u128, tate.m), p, k) / (p as u128);
        let lq = log_p_one_plus_pz(pow_mod_u128(uq_rec, (p - 1) as u128, tate.m), p, k) / (p as u128);
        let m_rec = mul_mod_u128(lq, inv_mod_u128(l0, m_sub).unwrap(), m_sub);
        assert_eq!(m_rec, (m_secret as u128) % m_sub);
    }

    #[test]
    fn test_kedlaya_cm_j0_c2_zero() {
        // For j = 0 curve y^2 = x^3 + 1 at ordinary prime p = 7 (#E = 12, a_7 = -4), E_2 = 0 => c2 = 0!
        let p = 7u64;
        let k = 4u32;
        let (_, _, _, _, _, c2) = kedlaya_frobenius_c2(p, k, 0, 1, -4);
        assert_eq!(c2, 0);
    }

    #[test]
    fn test_teichmuller_torsion_annihilation() {
        let curve = CurveFp::new(1009, 3, 7).unwrap();
        let n = curve.order();
        assert_ne!(n, 1009);
        let mut rng = math::SplitMix64::new(42);
        let pt = curve.random_point(&mut rng);
        let PointFp::Aff(px, py) = pt else { panic!() };
        let k = 4u32;
        let m = pow_u128(1009, k);
        let ez = CurveZpk::new(1009, m, 3, 7);
        let fg = FormalGroupZpk::new(1009, k, m, 3, 7);
        let init = ez.hensel_lift_y(px as u128, py).unwrap();
        let tau = teichmuller_lift(&ez, &fg, n, init);
        let n_tau = ez.mul(n, tau);
        let t_val = ez.formal_t(n_tau).unwrap();
        assert_eq!(t_val, 0);
        assert_eq!(fg.eval_log(t_val), 0);
        assert_eq!(fg.eval_depth2_coleman(0, 1), 0);
    }
}
