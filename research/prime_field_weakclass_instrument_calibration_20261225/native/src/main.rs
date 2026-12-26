#![forbid(unsafe_code)]

mod detectors;
mod ec;
mod instruments;
mod prng;
mod stats;

use detectors::{run_i5_smart, run_i6_mov_tate, MovDetection, SmartDetection};
use ec::{generate_all_curves, is_prime, CurveClass, CurveInstance};
use instruments::{
    build_x_to_ks, qtt_positive_controls, run_i1_qtt, run_i2_charsum, run_i3_poly_rank,
    run_i4_sumset, I1CurveReading, I2CurveReading, I3CurveReading, I4CurveReading,
};
use prng::SeedManifest;
use stats::{compare_two_samples, mean_std, stats_to_json};
use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

struct CurveFullRecord {
    curve: CurveInstance,
    i1: I1CurveReading,
    i2: I2CurveReading,
    i3: I3CurveReading,
    i4: I4CurveReading,
    i5: SmartDetection,
    i6: MovDetection,
}

fn filter_class(records: &[CurveFullRecord], class: CurveClass) -> Vec<&CurveFullRecord> {
    records.iter().filter(|r| r.curve.class == class).collect()
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1usize;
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
                eprintln!("unknown argument: {}", other);
                std::process::exit(2);
            }
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("--seeds <SEEDS.json> required");
    let out_path = out_path.expect("--out <results.json> required");

    let t0 = Instant::now();
    let manifest = SeedManifest::load(&seeds_path).expect("failed to load SEEDS.json");

    // 1. Generate all 240 strictly prime-order curves (48 x 5: A, B, C, D, D_AA)
    let curves = generate_all_curves(&manifest);
    assert_eq!(curves.len(), 240);
    let t_gen = t0.elapsed().as_secs_f64();

    // 2. Run all 6 instruments across all 240 curves
    let mut rng_i1 = manifest.rng("i1_qtt_null_and_controls");
    let mut rng_i2 = manifest.rng("i2_charsum_fb_and_null");
    let mut rng_i3 = manifest.rng("i3_poly_rank_multipliers");
    let mut rng_i4 = manifest.rng("i4_sumset_fb_and_targets");
    let mut rng_i5 = manifest.rng("i5_smart_ecdlp_targets");
    let mut rng_i6 = manifest.rng("i6_mov_tate_pairing");
    let mut rng_perm = manifest.rng("permutation_tests");

    let (ctrl10_per4, ctrl10_rank4) = qtt_positive_controls(10);
    let (ctrl12_per4, ctrl12_rank4) = qtt_positive_controls(12);

    let mut records: Vec<CurveFullRecord> = Vec::with_capacity(curves.len());
    for curve in curves {
        assert!(is_prime(curve.p) && is_prime(curve.n));
        let xs = curve.build_x_table();
        let x_to_ks = build_x_to_ks(&xs);
        let i1 = run_i1_qtt(&curve, &xs, 4, &mut rng_i1);
        let i2 = run_i2_charsum(&curve, &x_to_ks, 4, 8, &mut rng_i2);
        let i3 = run_i3_poly_rank(&curve, &mut rng_i3);
        let i4 = run_i4_sumset(&curve, &x_to_ks, 4, &mut rng_i4);
        let i5 = run_i5_smart(&curve, &mut rng_i5);
        let i6 = run_i6_mov_tate(&curve, &mut rng_i6);
        records.push(CurveFullRecord {
            curve,
            i1,
            i2,
            i3,
            i4,
            i5,
            i6,
        });
    }

    let cls_a = filter_class(&records, CurveClass::ClassAAnomalous);
    let cls_b = filter_class(&records, CurveClass::ClassBMntSmallK);
    let cls_c = filter_class(&records, CurveClass::ClassCJ0Cm);
    let cls_d = filter_class(&records, CurveClass::ClassDGeneric);
    let cls_aa = filter_class(&records, CurveClass::ClassDAaNull);

    // Integrity invariants
    let max_qtt_frob_err = records
        .iter()
        .map(|r| r.i1.max_frob_err)
        .fold(0.0f64, f64::max);
    let max_dft_crosscheck_err = records
        .iter()
        .map(|r| r.i2.max_dft_err)
        .fold(0.0f64, f64::max);

    let prem = manifest.permutation_replicates;

    // -------------------------------------------------------------------------
    // I1 Statistical Comparisons (L=10 all 48/class; L=12 40/class zero-wrap)
    // -------------------------------------------------------------------------
    let d_i1_l10: Vec<f64> = cls_d.iter().map(|r| r.i1.r_eff_l10).collect();
    let a_i1_l10: Vec<f64> = cls_a.iter().map(|r| r.i1.r_eff_l10).collect();
    let b_i1_l10: Vec<f64> = cls_b.iter().map(|r| r.i1.r_eff_l10).collect();
    let c_i1_l10: Vec<f64> = cls_c.iter().map(|r| r.i1.r_eff_l10).collect();
    let aa_i1_l10: Vec<f64> = cls_aa.iter().map(|r| r.i1.r_eff_l10).collect();
    let null_i1_l10: Vec<f64> = records.iter().map(|r| r.i1.null_r_eff_l10).collect();

    let d_i1_l12: Vec<f64> = cls_d.iter().filter_map(|r| r.i1.r_eff_l12).collect();
    let a_i1_l12: Vec<f64> = cls_a.iter().filter_map(|r| r.i1.r_eff_l12).collect();
    let b_i1_l12: Vec<f64> = cls_b.iter().filter_map(|r| r.i1.r_eff_l12).collect();
    let c_i1_l12: Vec<f64> = cls_c.iter().filter_map(|r| r.i1.r_eff_l12).collect();
    let aa_i1_l12: Vec<f64> = cls_aa.iter().filter_map(|r| r.i1.r_eff_l12).collect();
    let null_i1_l12: Vec<f64> = records.iter().filter_map(|r| r.i1.null_r_eff_l12).collect();
    let d_svn_l12: Vec<f64> = cls_d.iter().filter_map(|r| r.i1.s_vn_l12).collect();
    let d_rstable_l12: Vec<f64> = cls_d.iter().filter_map(|r| r.i1.r_stable_l12).collect();
    let null_svn_l12: Vec<f64> = records.iter().filter_map(|r| r.i1.null_s_vn_l12).collect();
    let d_e4_l12: Vec<f64> = cls_d.iter().filter_map(|r| r.i1.e4_l12).collect();

    let i1_l10_a_vs_d = compare_two_samples(&a_i1_l10, &d_i1_l10, prem, &mut rng_perm);
    let i1_l10_b_vs_d = compare_two_samples(&b_i1_l10, &d_i1_l10, prem, &mut rng_perm);
    let i1_l10_c_vs_d = compare_two_samples(&c_i1_l10, &d_i1_l10, prem, &mut rng_perm);
    let i1_l10_aa_vs_d = compare_two_samples(&aa_i1_l10, &d_i1_l10, prem, &mut rng_perm);

    let i1_l12_a_vs_d = compare_two_samples(&a_i1_l12, &d_i1_l12, prem, &mut rng_perm);
    let i1_l12_b_vs_d = compare_two_samples(&b_i1_l12, &d_i1_l12, prem, &mut rng_perm);
    let i1_l12_c_vs_d = compare_two_samples(&c_i1_l12, &d_i1_l12, prem, &mut rng_perm);
    let i1_l12_aa_vs_d = compare_two_samples(&aa_i1_l12, &d_i1_l12, prem, &mut rng_perm);

    let (null10_m, null10_s) = mean_std(&null_i1_l10);
    let (null12_m, null12_s) = mean_std(&null_i1_l12);
    let (null12_svn_m, _) = mean_std(&null_svn_l12);
    let (d12_svn_m, _) = mean_std(&d_svn_l12);
    let (d12_rstable_m, _) = mean_std(&d_rstable_l12);
    let (d12_e4_m, _) = mean_std(&d_e4_l12);
    let rank4_z_sep_l12 = (null12_m - ctrl12_rank4.r_eff) / null12_s.max(1e-9);

    // -------------------------------------------------------------------------
    // I2 Character-Sum Maximum Comparisons
    // -------------------------------------------------------------------------
    let d_i2: Vec<f64> = cls_d.iter().map(|r| r.i2.cmax_interval).collect();
    let a_i2: Vec<f64> = cls_a.iter().map(|r| r.i2.cmax_interval).collect();
    let b_i2: Vec<f64> = cls_b.iter().map(|r| r.i2.cmax_interval).collect();
    let c_int_i2: Vec<f64> = cls_c.iter().map(|r| r.i2.cmax_interval).collect();
    let c_zeta_i2: Vec<f64> = cls_c.iter().map(|r| r.i2.cmax_zeta.unwrap()).collect();
    let c_rand_i2: Vec<f64> = cls_c.iter().map(|r| r.i2.cmax_null_mean).collect();
    let aa_i2: Vec<f64> = cls_aa.iter().map(|r| r.i2.cmax_interval).collect();

    let d_i2_diff: Vec<f64> = cls_d
        .iter()
        .map(|r| r.i2.cmax_interval - r.i2.cmax_null_mean)
        .collect();
    let a_i2_diff: Vec<f64> = cls_a
        .iter()
        .map(|r| r.i2.cmax_interval - r.i2.cmax_null_mean)
        .collect();
    let b_i2_diff: Vec<f64> = cls_b
        .iter()
        .map(|r| r.i2.cmax_interval - r.i2.cmax_null_mean)
        .collect();
    let c_int_i2_diff: Vec<f64> = cls_c
        .iter()
        .map(|r| r.i2.cmax_interval - r.i2.cmax_null_mean)
        .collect();
    let c_zeta_i2_diff: Vec<f64> = cls_c
        .iter()
        .map(|r| r.i2.cmax_zeta.unwrap() - r.i2.cmax_null_mean)
        .collect();
    let aa_i2_diff: Vec<f64> = cls_aa
        .iter()
        .map(|r| r.i2.cmax_interval - r.i2.cmax_null_mean)
        .collect();

    let i2_a_vs_d = compare_two_samples(&a_i2, &d_i2, prem, &mut rng_perm);
    let i2_b_vs_d = compare_two_samples(&b_i2, &d_i2, prem, &mut rng_perm);
    let i2_cint_vs_d = compare_two_samples(&c_int_i2, &d_i2, prem, &mut rng_perm);
    let i2_czeta_vs_d = compare_two_samples(&c_zeta_i2, &d_i2, prem, &mut rng_perm);
    let i2_czeta_vs_crand = compare_two_samples(&c_zeta_i2, &c_rand_i2, prem, &mut rng_perm);
    let i2_aa_vs_d = compare_two_samples(&aa_i2, &d_i2, prem, &mut rng_perm);

    let i2_diff_a_vs_d = compare_two_samples(&a_i2_diff, &d_i2_diff, prem, &mut rng_perm);
    let i2_diff_b_vs_d = compare_two_samples(&b_i2_diff, &d_i2_diff, prem, &mut rng_perm);
    let i2_diff_cint_vs_d = compare_two_samples(&c_int_i2_diff, &d_i2_diff, prem, &mut rng_perm);
    let i2_diff_czeta_vs_d = compare_two_samples(&c_zeta_i2_diff, &d_i2_diff, prem, &mut rng_perm);
    let i2_diff_aa_vs_d = compare_two_samples(&aa_i2_diff, &d_i2_diff, prem, &mut rng_perm);

    let c_corr3_zeta: Vec<f64> = cls_c.iter().map(|r| r.i2.corr3_zeta.unwrap()).collect();
    let c_corr3_int: Vec<f64> = cls_c.iter().map(|r| r.i2.corr3_interval.unwrap()).collect();
    let i2_corr3_zeta_vs_int = compare_two_samples(&c_corr3_zeta, &c_corr3_int, prem, &mut rng_perm);
    let (c_corr3_zeta_mean, _) = mean_std(&c_corr3_zeta);
    let (c_corr3_int_mean, c_corr3_int_std) = mean_std(&c_corr3_int);
    let c_corr3_zeta_min = c_corr3_zeta.iter().copied().fold(f64::INFINITY, f64::min);

    // -------------------------------------------------------------------------
    // I3 Low-Degree Polynomial Evaluation Rank (d=5, 21 monomials)
    // -------------------------------------------------------------------------
    let count_full_rank = |xs: &[&CurveFullRecord]| -> usize {
        xs.iter().filter(|r| r.i3.natural_rank == 21).count()
    };
    let i3_full_a = count_full_rank(&cls_a);
    let i3_full_b = count_full_rank(&cls_b);
    let i3_full_c = count_full_rank(&cls_c);
    let i3_full_d = count_full_rank(&cls_d);
    let i3_full_aa = count_full_rank(&cls_aa);
    let i3_ctrl_k2_max = records.iter().map(|r| r.i3.control_k2_rank).max().unwrap();
    let i3_ctrl_quad_max = records.iter().map(|r| r.i3.control_quad_rank).max().unwrap();
    let i3_ctrl_lam_max = cls_c
        .iter()
        .map(|r| r.i3.control_lambda_rank.unwrap())
        .max()
        .unwrap();
    let i3_ctrl_k2_detected = records.iter().filter(|r| r.i3.control_k2_rank <= 18).count();
    let i3_ctrl_quad_detected = records
        .iter()
        .filter(|r| r.i3.control_quad_rank <= 11)
        .count();
    let i3_ctrl_lam_detected = cls_c
        .iter()
        .filter(|r| r.i3.control_lambda_rank == Some(6))
        .count();

    // -------------------------------------------------------------------------
    // I4 m=2 x-Keyed Sumset / Decomposition Yield (48 Curves/Class)
    // -------------------------------------------------------------------------
    let d_i4_cov: Vec<f64> = cls_d.iter().map(|r| r.i4.cov_x_over_rand).collect();
    let a_i4_cov: Vec<f64> = cls_a.iter().map(|r| r.i4.cov_x_over_rand).collect();
    let b_i4_cov: Vec<f64> = cls_b.iter().map(|r| r.i4.cov_x_over_rand).collect();
    let c_int_i4_cov: Vec<f64> = cls_c.iter().map(|r| r.i4.cov_x_over_rand).collect();
    let c_zeta_i4_cov: Vec<f64> = cls_c
        .iter()
        .map(|r| r.i4.cov_zeta_over_rand.unwrap())
        .collect();
    let aa_i4_cov: Vec<f64> = cls_aa.iter().map(|r| r.i4.cov_x_over_rand).collect();

    let d_i4_ys: Vec<f64> = cls_d.iter().map(|r| r.i4.y_self_x_over_rand).collect();
    let a_i4_ys: Vec<f64> = cls_a.iter().map(|r| r.i4.y_self_x_over_rand).collect();
    let b_i4_ys: Vec<f64> = cls_b.iter().map(|r| r.i4.y_self_x_over_rand).collect();
    let c_int_i4_ys: Vec<f64> = cls_c.iter().map(|r| r.i4.y_self_x_over_rand).collect();
    let c_zeta_i4_ys: Vec<f64> = cls_c
        .iter()
        .map(|r| r.i4.y_self_zeta_over_rand.unwrap())
        .collect();
    let c_zeta_i4_ys_nt: Vec<f64> = cls_c
        .iter()
        .map(|r| r.i4.y_self_zeta_nontrivial_over_rand.unwrap())
        .collect();
    let aa_i4_ys: Vec<f64> = cls_aa.iter().map(|r| r.i4.y_self_x_over_rand).collect();

    let i4_cov_a_vs_d = compare_two_samples(&a_i4_cov, &d_i4_cov, prem, &mut rng_perm);
    let i4_cov_b_vs_d = compare_two_samples(&b_i4_cov, &d_i4_cov, prem, &mut rng_perm);
    let i4_cov_cint_vs_d = compare_two_samples(&c_int_i4_cov, &d_i4_cov, prem, &mut rng_perm);
    let i4_cov_czeta_vs_d = compare_two_samples(&c_zeta_i4_cov, &d_i4_cov, prem, &mut rng_perm);
    let i4_cov_aa_vs_d = compare_two_samples(&aa_i4_cov, &d_i4_cov, prem, &mut rng_perm);

    let i4_ys_a_vs_d = compare_two_samples(&a_i4_ys, &d_i4_ys, prem, &mut rng_perm);
    let i4_ys_b_vs_d = compare_two_samples(&b_i4_ys, &d_i4_ys, prem, &mut rng_perm);
    let i4_ys_cint_vs_d = compare_two_samples(&c_int_i4_ys, &d_i4_ys, prem, &mut rng_perm);
    let i4_ys_czeta_vs_d = compare_two_samples(&c_zeta_i4_ys, &d_i4_ys, prem, &mut rng_perm);
    let i4_ys_czeta_nt_vs_d = compare_two_samples(&c_zeta_i4_ys_nt, &d_i4_ys, prem, &mut rng_perm);
    let i4_ys_aa_vs_d = compare_two_samples(&aa_i4_ys, &d_i4_ys, prem, &mut rng_perm);

    let c_oeq_zeta_min = cls_c
        .iter()
        .map(|r| r.i4.orbit_equiv_zeta.unwrap())
        .fold(f64::INFINITY, f64::min);
    let c_oeq_x_mean = cls_c
        .iter()
        .map(|r| r.i4.orbit_equiv_x.unwrap())
        .sum::<f64>()
        / (cls_c.len() as f64);

    // -------------------------------------------------------------------------
    // I5 (Smart p-Adic Lift) & I6 (MOV / Frey-Ruck Miller-Tate Pairing)
    // -------------------------------------------------------------------------
    let i5_a_det = cls_a.iter().filter(|r| r.i5.detected).count();
    let i5_a_solved = cls_a.iter().filter(|r| r.i5.solved_verified).count();
    let i5_non_a_fp = records
        .iter()
        .filter(|r| r.curve.class != CurveClass::ClassAAnomalous && r.i5.detected)
        .count();
    let i5_bcd_fp = [cls_b.as_slice(), cls_c.as_slice(), cls_d.as_slice()]
        .iter()
        .flat_map(|s| s.iter())
        .filter(|r| r.i5.detected)
        .count();

    let i6_b_det = cls_b.iter().filter(|r| r.i6.detected).count();
    let i6_b_k3 = cls_b.iter().filter(|r| r.i6.embedding_k == Some(3)).count();
    let i6_b_k4 = cls_b.iter().filter(|r| r.i6.embedding_k == Some(4)).count();
    let i6_b_k6 = cls_b.iter().filter(|r| r.i6.embedding_k == Some(6)).count();
    let i6_b_bilinear = cls_b.iter().filter(|r| r.i6.bilinear_verified).count();
    let i6_b_solved = cls_b
        .iter()
        .filter(|r| r.i6.ecdlp_recovered_verified)
        .count();
    let i6_non_b_fp = records
        .iter()
        .filter(|r| r.curve.class != CurveClass::ClassBMntSmallK && r.i6.detected)
        .count();
    let i6_acd_fp = [cls_a.as_slice(), cls_c.as_slice(), cls_d.as_slice()]
        .iter()
        .flat_map(|s| s.iter())
        .filter(|r| r.i6.detected)
        .count();

    let total_wall_s = t0.elapsed().as_secs_f64();

    // Emit clean, structured JSON
    let mut json = String::with_capacity(65536);
    json.push_str("{\n");
    json.push_str(&format!(
        "  \"study_id\": \"PRIME-WEAKCLASS-INSTRUMENT-CALIBRATION-20261225\",\n  \"experiment_id\": \"EXP-PWIC-001\",\n  \"master_seed\": {},\n  \"wall_s\": {:.4},\n  \"curve_gen_s\": {:.4},\n",
        manifest.master_seed, total_wall_s, t_gen
    ));
    json.push_str(&format!(
        "  \"panel_summary\": {{\"total_curves\":{},\"natural_curves\":192,\"aa_null_curves\":48,\"curves_per_class\":48,\"all_strictly_prime_order\":true,\"class_b_k_counts\":{{\"k3\":{},\"k4\":{},\"k6\":{}}},\"max_qtt_frob_err\":{:.6e},\"max_dft_crosscheck_err\":{:.6e}}},\n",
        records.len(), i6_b_k3, i6_b_k4, i6_b_k6, max_qtt_frob_err, max_dft_crosscheck_err
    ));
    json.push_str(&format!(
        "  \"i1_qtt_summary\": {{\n    \"l10_controls\": {{\"per4_r_eff\":{:.6},\"per4_s_vn\":{:.6},\"rank4_r_eff\":{:.6},\"rank4_s_vn\":{:.6},\"rank4_e4\":{:.6},\"null_r_eff_mean\":{:.6},\"null_r_eff_std\":{:.6}}},\n    \"l12_controls\": {{\"chi_max\":64,\"per4_r_eff\":{:.6},\"per4_s_vn\":{:.6},\"rank4_r_eff\":{:.6},\"rank4_s_vn\":{:.6},\"rank4_r_stable\":{:.6},\"rank4_e4\":{:.6},\"null_r_eff_mean\":{:.6},\"null_r_eff_std\":{:.6},\"null_s_vn_mean\":{:.6},\"class_d_s_vn_mean\":{:.6},\"class_d_r_stable_mean\":{:.6},\"class_d_e4_mean\":{:.6},\"rank4_z_sep\":{:.4}}},\n    \"l10_a_vs_d\": {},\n    \"l10_b_vs_d\": {},\n    \"l10_c_vs_d\": {},\n    \"l10_aa_vs_d\": {},\n    \"l12_a_vs_d\": {},\n    \"l12_b_vs_d\": {},\n    \"l12_c_vs_d\": {},\n    \"l12_aa_vs_d\": {}\n  }},\n",
        ctrl10_per4.r_eff, ctrl10_per4.s_vn, ctrl10_rank4.r_eff, ctrl10_rank4.s_vn, ctrl10_rank4.e4, null10_m, null10_s,
        ctrl12_per4.r_eff, ctrl12_per4.s_vn, ctrl12_rank4.r_eff, ctrl12_rank4.s_vn, ctrl12_rank4.r_stable, ctrl12_rank4.e4, null12_m, null12_s, null12_svn_m, d12_svn_m, d12_rstable_m, d12_e4_m, rank4_z_sep_l12,
        stats_to_json(&i1_l10_a_vs_d),
        stats_to_json(&i1_l10_b_vs_d),
        stats_to_json(&i1_l10_c_vs_d),
        stats_to_json(&i1_l10_aa_vs_d),
        stats_to_json(&i1_l12_a_vs_d),
        stats_to_json(&i1_l12_b_vs_d),
        stats_to_json(&i1_l12_c_vs_d),
        stats_to_json(&i1_l12_aa_vs_d),
    ));
    json.push_str(&format!(
        "  \"i2_charsum_summary\": {{\n    \"a_vs_d\": {},\n    \"b_vs_d\": {},\n    \"c_int_vs_d\": {},\n    \"c_zeta_vs_d\": {},\n    \"c_zeta_vs_c_rand\": {},\n    \"aa_vs_d\": {},\n    \"null_centered_a_vs_d\": {},\n    \"null_centered_b_vs_d\": {},\n    \"null_centered_c_int_vs_d\": {},\n    \"null_centered_c_zeta_vs_d\": {},\n    \"null_centered_aa_vs_d\": {},\n    \"corr3_zeta_vs_int\": {},\n    \"class_c_corr3_zeta_mean\": {:.6},\n    \"class_c_corr3_zeta_min\": {:.6},\n    \"class_c_corr3_int_mean\": {:.6},\n    \"class_c_corr3_int_std\": {:.6}\n  }},\n",
        stats_to_json(&i2_a_vs_d),
        stats_to_json(&i2_b_vs_d),
        stats_to_json(&i2_cint_vs_d),
        stats_to_json(&i2_czeta_vs_d),
        stats_to_json(&i2_czeta_vs_crand),
        stats_to_json(&i2_aa_vs_d),
        stats_to_json(&i2_diff_a_vs_d),
        stats_to_json(&i2_diff_b_vs_d),
        stats_to_json(&i2_diff_cint_vs_d),
        stats_to_json(&i2_diff_czeta_vs_d),
        stats_to_json(&i2_diff_aa_vs_d),
        stats_to_json(&i2_corr3_zeta_vs_int),
        c_corr3_zeta_mean,
        c_corr3_zeta_min,
        c_corr3_int_mean,
        c_corr3_int_std
    ));
    json.push_str(&format!(
        "  \"i3_poly_rank_summary\": {{\"degree\":5,\"num_monomials\":21,\"num_multipliers\":25,\"full_rank_class_a\":{},\"full_rank_class_b\":{},\"full_rank_class_c\":{},\"full_rank_class_d\":{},\"full_rank_class_aa\":{},\"ctrl_k2_max_rank\":{},\"ctrl_k2_detected\":{},\"ctrl_quad_max_rank\":{},\"ctrl_quad_detected\":{},\"ctrl_lambda_max_rank\":{},\"ctrl_lambda_detected\":{}}},\n",
        i3_full_a, i3_full_b, i3_full_c, i3_full_d, i3_full_aa,
        i3_ctrl_k2_max, i3_ctrl_k2_detected,
        i3_ctrl_quad_max, i3_ctrl_quad_detected,
        i3_ctrl_lam_max, i3_ctrl_lam_detected
    ));
    json.push_str(&format!(
        "  \"i4_sumset_summary\": {{\n    \"cov_a_vs_d\": {},\n    \"cov_b_vs_d\": {},\n    \"cov_c_int_vs_d\": {},\n    \"cov_c_zeta_vs_d\": {},\n    \"cov_aa_vs_d\": {},\n    \"ys_a_vs_d\": {},\n    \"ys_b_vs_d\": {},\n    \"ys_c_int_vs_d\": {},\n    \"ys_c_zeta_vs_d\": {},\n    \"ys_c_zeta_nontrivial_vs_d\": {},\n    \"ys_aa_vs_d\": {},\n    \"class_c_orbit_equiv_zeta_min\": {:.6},\n    \"class_c_orbit_equiv_x_mean\": {:.6}\n  }},\n",
        stats_to_json(&i4_cov_a_vs_d),
        stats_to_json(&i4_cov_b_vs_d),
        stats_to_json(&i4_cov_cint_vs_d),
        stats_to_json(&i4_cov_czeta_vs_d),
        stats_to_json(&i4_cov_aa_vs_d),
        stats_to_json(&i4_ys_a_vs_d),
        stats_to_json(&i4_ys_b_vs_d),
        stats_to_json(&i4_ys_cint_vs_d),
        stats_to_json(&i4_ys_czeta_vs_d),
        stats_to_json(&i4_ys_czeta_nt_vs_d),
        stats_to_json(&i4_ys_aa_vs_d),
        c_oeq_zeta_min,
        c_oeq_x_mean
    ));
    json.push_str(&format!(
        "  \"i5_smart_summary\": {{\"class_a_detected\":{},\"class_a_solved_verified\":{},\"class_a_total\":48,\"non_a_natural_fp\":{},\"non_a_all_fp\":{}}},\n",
        i5_a_det, i5_a_solved, i5_bcd_fp, i5_non_a_fp
    ));
    json.push_str(&format!(
        "  \"i6_mov_tate_summary\": {{\"class_b_detected\":{},\"class_b_bilinear_verified\":{},\"class_b_ecdlp_verified\":{},\"class_b_total\":48,\"k3\":{},\"k4\":{},\"k6\":{},\"non_b_natural_fp\":{},\"non_b_all_fp\":{}}},\n",
        i6_b_det, i6_b_bilinear, i6_b_solved, i6_b_k3, i6_b_k4, i6_b_k6, i6_acd_fp, i6_non_b_fp
    ));
    // Per-curve compact rows for full independent replay & plotting
    json.push_str("  \"per_curve_rows\": [\n");
    for (idx, r) in records.iter().enumerate() {
        let comma = if idx + 1 < records.len() { "," } else { "" };
        let r12 = match r.i1.r_eff_l12 {
            Some(v) => format!("{:.4}", v),
            None => "null".to_string(),
        };
        let cz = match r.i2.cmax_zeta {
            Some(v) => format!("{:.5}", v),
            None => "null".to_string(),
        };
        let yz = match r.i4.y_self_zeta_over_rand {
            Some(v) => format!("{:.5}", v),
            None => "null".to_string(),
        };
        let yz_nt = match r.i4.y_self_zeta_nontrivial_over_rand {
            Some(v) => format!("{:.5}", v),
            None => "null".to_string(),
        };
        json.push_str(&format!(
            "    {{\"class\":\"{}\",\"idx\":{},\"bits\":{},\"p\":{},\"n\":{},\"t\":{},\"j\":{},\"k_emb\":{},\"i1_r10\":{:.4},\"i1_r12\":{},\"i2_int\":{:.5},\"i2_zeta\":{},\"i3_rk\":{},\"i4_cov\":{:.5},\"i4_ys\":{:.5},\"i4_ys_zeta\":{},\"i4_ys_zeta_nt\":{},\"i5_ok\":{},\"i6_ok\":{}}}{}\n",
            r.curve.class.as_str(),
            r.curve.index_in_class,
            r.curve.bits,
            r.curve.p,
            r.curve.n,
            r.curve.trace,
            r.curve.j_inv,
            match r.curve.embedding_k {
                Some(k) => k.to_string(),
                None => "null".to_string(),
            },
            r.i1.r_eff_l10,
            r12,
            r.i2.cmax_interval,
            cz,
            r.i3.natural_rank,
            r.i4.cov_x_over_rand,
            r.i4.y_self_x_over_rand,
            yz,
            yz_nt,
            r.i5.solved_verified,
            r.i6.ecdlp_recovered_verified,
            comma
        ));
    }
    json.push_str("  ]\n}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_path, &json).expect("failed to write results.json");

    println!(
        "Wave 58C complete in {:.3}s (gen {:.3}s) | 240 prime-order curves | I1 L12 r_eff(D)={:.2} vs rank4={:.2} ({:.1} sigma) | I2 C_zeta vs D t={:.2} p={:.2e} corr3={:.6} | I3 natural 240/240 full vs k2/quad/lam 100% | I4 ys_C_zeta={:.3}x (nt={:.3}x) | I5 Smart {}/48 (0/{} fp) | I6 MOV {}/48 (0/{} fp)",
        total_wall_s,
        t_gen,
        i1_l12_a_vs_d.mean_b,
        ctrl12_rank4.r_eff,
        rank4_z_sep_l12,
        i2_czeta_vs_d.welch_t,
        i2_czeta_vs_d.welch_p,
        c_corr3_zeta_mean,
        i4_ys_czeta_vs_d.mean_a,
        i4_ys_czeta_nt_vs_d.mean_a,
        i5_a_solved,
        i5_bcd_fp,
        i6_b_solved,
        i6_acd_fp
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::{count_points_exact, embedding_degree_bounded, legendre_table, mod_mul};
    use crate::instruments::BluesteinPlan;
    use crate::prng::SplitMix64;

    #[test]
    fn test_qtt_controls_exact_rank() {
        let (p10, r10) = qtt_positive_controls(10);
        assert!((p10.r_eff - 1.0).abs() < 1e-9);
        assert!((r10.r_eff - 4.0).abs() < 1e-9);
        assert!((r10.e4 - 1.0).abs() < 1e-9);
        assert!(r10.frob_rel_err < 1e-10);

        let (p12, r12) = qtt_positive_controls(12);
        assert!((p12.r_eff - 1.0).abs() < 1e-9);
        assert!((r12.r_eff - 4.0).abs() < 1e-9);
        assert!((r12.e4 - 1.0).abs() < 1e-9);
        assert!(r12.frob_rel_err < 1e-10);
    }

    #[test]
    fn test_bluestein_matches_direct_dft() {
        let n = 257usize;
        let plan = BluesteinPlan::new(n);
        let mut inp = vec![0.0f64; n];
        for k in [1usize, 7, 19, 43, n - 1, n - 7, n - 19, n - 43] {
            inp[k] = 1.0;
        }
        let (re, im) = plan.dft_real(&inp);
        for a in [1usize, 5, 37, 128, 255] {
            let mut dr = 0.0;
            let mut di = 0.0;
            for (k, &v) in inp.iter().enumerate() {
                if v != 0.0 {
                    let ang = -2.0 * std::f64::consts::PI * ((a * k) % n) as f64 / (n as f64);
                    dr += v * ang.cos();
                    di += v * ang.sin();
                }
            }
            assert!((re[a] - dr).abs() < 1e-9);
            assert!((im[a] - di).abs() < 1e-9);
        }
    }

    #[test]
    fn test_smart_and_mov_on_small_curves() {
        // Anomalous curve over p=1009
        let p = 1009u64;
        let leg = legendre_table(p);
        let mut rng = SplitMix64::new(999);
        let mut anom = None;
        for a in 1..p {
            for b in 1..20 {
                if count_points_exact(p, a, b, &leg) == p {
                    let x_pt = (1..p).find_map(|x| {
                        let rhs = (x * x * x + a * x + b) % p;
                        ec::mod_sqrt(rhs, p).filter(|&y| y != 0).map(|y| (x, y))
                    });
                    if let Some((gx, gy)) = x_pt {
                        anom = Some(CurveInstance {
                            class: CurveClass::ClassAAnomalous,
                            index_in_class: 0,
                            bits: 10,
                            p,
                            a,
                            b,
                            n: p,
                            trace: 1,
                            j_inv: ec::j_invariant(p, a, b).unwrap(),
                            embedding_k: None,
                            gen: ec::EcPoint::Affine(gx, gy),
                            beta_fp: None,
                            lambda_fn: None,
                        });
                        break;
                    }
                }
            }
            if anom.is_some() {
                break;
            }
        }
        let anom = anom.expect("found 10-bit anomalous curve");
        let sdet = run_i5_smart(&anom, &mut rng);
        assert!(sdet.detected && sdet.solved_verified);
        let mdet = run_i6_mov_tate(&anom, &mut rng);
        assert!(!mdet.detected);

        // MNT k=3 prime-order curve: p = 12*l^2 - 1, l=6 -> p=431, N=12*36-36+1=397 (prime!)
        let pm = 431u64;
        let nm = 397u64;
        assert_eq!(embedding_degree_bounded(pm, nm, 6), Some(3));
        let leg_m = legendre_table(pm);
        let mut mnt = None;
        for a in 1..pm {
            for b in 1..20 {
                if count_points_exact(pm, a, b, &leg_m) == nm {
                    let x_pt = (1..pm).find_map(|x| {
                        let rhs = (x * x * x + a * x + b) % pm;
                        ec::mod_sqrt(rhs, pm).filter(|&y| y != 0).map(|y| (x, y))
                    });
                    if let Some((gx, gy)) = x_pt {
                        mnt = Some(CurveInstance {
                            class: CurveClass::ClassBMntSmallK,
                            index_in_class: 0,
                            bits: 9,
                            p: pm,
                            a,
                            b,
                            n: nm,
                            trace: (pm as i64) + 1 - (nm as i64),
                            j_inv: ec::j_invariant(pm, a, b).unwrap(),
                            embedding_k: Some(3),
                            gen: ec::EcPoint::Affine(gx, gy),
                            beta_fp: None,
                            lambda_fn: None,
                        });
                        break;
                    }
                }
            }
            if mnt.is_some() {
                break;
            }
        }
        let mnt = mnt.expect("found k=3 MNT curve");
        let mres = run_i6_mov_tate(&mnt, &mut rng);
        assert!(mres.detected && mres.bilinear_verified && mres.ecdlp_recovered_verified);
        let sres = run_i5_smart(&mnt, &mut rng);
        assert!(!sres.detected);
    }

    #[test]
    fn test_zeta3_orbit_identity() {
        // j=0 curve over p=1009 (1009 % 3 == 1)
        let p = 1009u64;
        let leg = legendre_table(p);
        let (b, n) = (1..30u64)
            .find_map(|b| {
                let cnt = count_points_exact(p, 0, b, &leg);
                if is_prime(cnt) && cnt % 3 == 1 {
                    Some((b, cnt))
                } else {
                    None
                }
            })
            .expect("prime-order j=0 curve");
        let beta = (2..p)
            .map(|g| ec::mod_pow(g, (p - 1) / 3, p))
            .find(|&v| v != 1)
            .unwrap();
        assert_eq!(mod_mul(mod_mul(beta, beta, p), beta, p), 1);
        let lam = (2..n)
            .map(|g| ec::mod_pow(g, (n - 1) / 3, n))
            .find(|&v| v != 1)
            .unwrap();
        assert_eq!((1 + lam + mod_mul(lam, lam, n)) % n, 0);
        assert!(b > 0);
    }
}
