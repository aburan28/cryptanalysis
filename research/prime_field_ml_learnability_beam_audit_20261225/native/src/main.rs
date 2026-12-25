#![forbid(unsafe_code)]

mod ec;
mod latent;
mod ml;
mod solvers;

use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use ec::{
    generate_cofactor2_legendre_curves, generate_prime_order_curves, sample_disjoint_scalars,
    Curve, Rng,
};
use latent::{
    build_pair_dataset, eval_torus_rotation_control, fit_eval_mlp_encoder, fit_eval_ridge_spectral,
    MlpEncoderCfg,
};
use ml::{
    build_dataset, eval_binary, fit_predict_gbdt_32x3, fit_predict_logreg_l2, fit_predict_mlp_h32,
    standardize, MlpClsCfg,
};
use solvers::{
    solve_cyclefree_pollard_rho, BernsteinLangeTable, BsgsTable, Exp9f7772Model,
};

const TARGET_NAMES: [&str; 3] = ["lsb", "msb", "parity"];
const LEARNER_NAMES: [&str; 3] = ["mlp_h32", "gbdt_32x3", "logreg_l2"];

#[derive(Clone, Debug)]
struct Panel1AggRow {
    regime: &'static str,
    bits: u32, // 0 means aggregate across all 6 rungs
    target: &'static str,
    learner: &'static str,
    n_curves: usize,
    n_test_total: usize,
    mean_acc: f64,
    mean_auc: f64,
    z_vs_chance: f64,
}

#[derive(Clone, Debug)]
struct Panel1ComparisonRow {
    target: &'static str,
    learner: &'static str,
    genuine_acc: f64,
    genuine_auc: f64,
    genuine_z: f64,
    null_acc: f64,
    null_auc: f64,
    diff_acc: f64,
    z_diff: f64,
    ci90_lo: f64,
    ci90_hi: f64,
    tost_equiv_1p5: bool,
    pos_planted_acc: f64,
    pos_planted_z: f64,
}

#[derive(Clone, Debug)]
struct Panel2RungArmRow {
    bits: u32,
    arm: &'static str,
    n_curves: usize,
    n_targets: usize,
    verified: usize,
    beam_hits: usize,
    beam_hit_rate: f64,
    beam_chance_ceiling: f64,
    mean_train_ops30: f64,
    mean_online_ops30: f64,
    mean_cold_ops30: f64,
    mean_amort_ops30: f64,
    mean_cold_wall_ms: f64,
    mean_amort_wall_ms: f64,
    mean_peak_table: f64,
    ratio_cold_vs_rho: f64,
    ratio_amort_vs_rho: f64,
}

#[derive(Clone, Debug)]
struct Panel3AggRow {
    regime: &'static str,
    encoder: &'static str,
    n_curves: usize,
    mean_train_r2_add: f64,
    mean_test_r2_add: f64,
    mean_test_r2_corr: f64,
    mean_test_std: f64,
}

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.0".to_string()
    }
}

fn run_learner(
    learner_idx: usize,
    x_tr: &[[f64; ml::FEAT_DIM]],
    y_tr: &[u8],
    x_te: &[[f64; ml::FEAT_DIM]],
    rng: &mut Rng,
) -> Vec<f64> {
    match learner_idx {
        0 => fit_predict_mlp_h32(
            x_tr,
            y_tr,
            x_te,
            MlpClsCfg {
                hidden: 32,
                epochs: 24,
                batch_size: 32,
                lr_max: 0.08,
                lr_min: 0.001,
                l2: 1e-4,
            },
            rng,
        ),
        1 => fit_predict_gbdt_32x3(x_tr, y_tr, x_te, 32, 3, 0.15, 1.0),
        2 => fit_predict_logreg_l2(x_tr, y_tr, x_te, 1e-2, 10),
        _ => unreachable!(),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results/measurements.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }

    let total_t0 = Instant::now();
    let mut used_curves: HashSet<(u64, u64, u64)> = HashSet::new();

    // =========================================================================
    // PANEL 1: Coordinate-to-Log-Bit Learnability Control Ladder (12b..22b)
    // =========================================================================
    let p1_rungs: [u32; 6] = [12, 14, 16, 18, 20, 22];
    let p1_curves_per_rung = 4usize;
    let p1_n_train = 1024usize;
    let p1_n_test = 1024usize;

    let mut p1_curve_rng = Rng::new(2026122501);
    let mut p1_cof2_rng = Rng::new(2026122502);
    let mut p1_split_rng = Rng::new(2026122503);
    let mut p1_learner_rng = Rng::new(2026122504);
    let mut p1_perm_rng = Rng::new(2026122505);

    let mut p1_prime_curves: Vec<Curve> = Vec::with_capacity(24);
    let mut p1_cof2_curves: Vec<Curve> = Vec::with_capacity(24);
    for &b in &p1_rungs {
        let min_ord = if b == 12 { 2200 } else { 1u64 << (b - 1) };
        p1_prime_curves.extend(generate_prime_order_curves(
            b,
            p1_curves_per_rung,
            min_ord,
            &mut p1_curve_rng,
            &mut used_curves,
        ));
        p1_cof2_curves.extend(generate_cofactor2_legendre_curves(
            b,
            p1_curves_per_rung,
            min_ord,
            &mut p1_cof2_rng,
        ));
    }

    let mut p1_rung_rows: Vec<Panel1AggRow> = Vec::new();
    // Accumulators over all 24 curves: [target][learner] -> (correct, total, auc_sum)
    let mut gen_tot = [[(0usize, 0usize, 0.0f64); 3]; 3];
    let mut null_tot = [[(0usize, 0usize, 0.0f64); 3]; 3];
    let mut plant_tot = [[(0usize, 0usize, 0.0f64); 3]; 3];
    let mut cof2_tot = [(0usize, 0usize, 0.0f64); 3];

    // Pre-sample disjoint splits per prime curve and per cofactor-2 curve
    let p1_prime_splits: Vec<(Vec<u64>, Vec<u64>)> = p1_prime_curves
        .iter()
        .map(|c| sample_disjoint_scalars(c.order, p1_n_train, p1_n_test, &mut p1_split_rng))
        .collect();
    let p1_cof2_splits: Vec<(Vec<u64>, Vec<u64>)> = p1_cof2_curves
        .iter()
        .map(|c| sample_disjoint_scalars(c.order, p1_n_train, p1_n_test, &mut p1_split_rng))
        .collect();

    // Authentic cofactor-2 Legendre positive control (LSB(k)) across all 6 rungs (24 curves)
    for (ri, &b) in p1_rungs.iter().enumerate() {
        let mut rung_acc = [(0usize, 0usize, 0.0f64); 3];
        for ci in 0..p1_curves_per_rung {
            let idx = ri * p1_curves_per_rung + ci;
            let curve = &p1_cof2_curves[idx];
            let (ref tr_k, ref te_k) = p1_cof2_splits[idx];
            let (x_tr_raw, y_tr) = build_dataset(curve, tr_k, 0, false);
            let (x_te_raw, y_te) = build_dataset(curve, te_k, 0, false);
            let (x_tr, x_te) = standardize(&x_tr_raw, &x_te_raw);
            for l in 0..3 {
                let probs = run_learner(l, &x_tr, &y_tr, &x_te, &mut p1_learner_rng);
                let (_, auc, corr) = eval_binary(&probs, &y_te);
                rung_acc[l].0 += corr;
                rung_acc[l].1 += y_te.len();
                rung_acc[l].2 += auc;
                cof2_tot[l].0 += corr;
                cof2_tot[l].1 += y_te.len();
                cof2_tot[l].2 += auc;
            }
        }
        for l in 0..3 {
            let acc = (rung_acc[l].0 as f64) / (rung_acc[l].1 as f64);
            let z = (acc - 0.5) / (0.5 / (rung_acc[l].1 as f64).sqrt());
            p1_rung_rows.push(Panel1AggRow {
                regime: "cofactor2_legendre_control",
                bits: b,
                target: "lsb",
                learner: LEARNER_NAMES[l],
                n_curves: p1_curves_per_rung,
                n_test_total: rung_acc[l].1,
                mean_acc: acc,
                mean_auc: rung_acc[l].2 / (p1_curves_per_rung as f64),
                z_vs_chance: z,
            });
        }
    }

    // Genuine prime-order E(F_p), random-relabelling permutation null, and planted coordinate-bit control
    for (ri, &b) in p1_rungs.iter().enumerate() {
        let mut r_gen = [[(0usize, 0usize, 0.0f64); 3]; 3];
        let mut r_null = [[(0usize, 0usize, 0.0f64); 3]; 3];
        let mut r_plant = [[(0usize, 0usize, 0.0f64); 3]; 3];

        for ci in 0..p1_curves_per_rung {
            let idx = ri * p1_curves_per_rung + ci;
            let curve = &p1_prime_curves[idx];
            let (ref tr_k, ref te_k) = p1_prime_splits[idx];

            // Compute genuine coordinates once per curve
            let (x_tr_raw, _) = build_dataset(curve, tr_k, 0, false);
            let (x_te_raw, _) = build_dataset(curve, te_k, 0, false);
            let (x_tr_std, x_te_std) = standardize(&x_tr_raw, &x_te_raw);

            for t in 0..3 {
                let y_tr: Vec<u8> = tr_k.iter().map(|&k| ml::target_bit(k, curve.order, t)).collect();
                let y_te: Vec<u8> = te_k.iter().map(|&k| ml::target_bit(k, curve.order, t)).collect();
                let mut y_tr_perm = y_tr.clone();
                p1_perm_rng.shuffle(&mut y_tr_perm);

                // Planted coordinate-bit control dataset (couple x bit 0 to target bit)
                let (xp_tr_raw, _) = build_dataset(curve, tr_k, t, true);
                let (xp_te_raw, _) = build_dataset(curve, te_k, t, true);
                let (xp_tr_std, xp_te_std) = standardize(&xp_tr_raw, &xp_te_raw);

                for l in 0..3 {
                    // Genuine prime-order
                    let probs_g = run_learner(l, &x_tr_std, &y_tr, &x_te_std, &mut p1_learner_rng);
                    let (_, auc_g, corr_g) = eval_binary(&probs_g, &y_te);
                    r_gen[t][l].0 += corr_g;
                    r_gen[t][l].1 += y_te.len();
                    r_gen[t][l].2 += auc_g;
                    gen_tot[t][l].0 += corr_g;
                    gen_tot[t][l].1 += y_te.len();
                    gen_tot[t][l].2 += auc_g;

                    // Random-relabelling permutation null
                    let probs_n = run_learner(l, &x_tr_std, &y_tr_perm, &x_te_std, &mut p1_learner_rng);
                    let (_, auc_n, corr_n) = eval_binary(&probs_n, &y_te);
                    r_null[t][l].0 += corr_n;
                    r_null[t][l].1 += y_te.len();
                    r_null[t][l].2 += auc_n;
                    null_tot[t][l].0 += corr_n;
                    null_tot[t][l].1 += y_te.len();
                    null_tot[t][l].2 += auc_n;

                    // Planted coordinate-bit positive control
                    let probs_p = run_learner(l, &xp_tr_std, &y_tr, &xp_te_std, &mut p1_learner_rng);
                    let (_, auc_p, corr_p) = eval_binary(&probs_p, &y_te);
                    r_plant[t][l].0 += corr_p;
                    r_plant[t][l].1 += y_te.len();
                    r_plant[t][l].2 += auc_p;
                    plant_tot[t][l].0 += corr_p;
                    plant_tot[t][l].1 += y_te.len();
                    plant_tot[t][l].2 += auc_p;
                }
            }
        }

        for t in 0..3 {
            for l in 0..3 {
                for (regime, acc_t) in [
                    ("genuine_prime_order", r_gen[t][l]),
                    ("permuted_null", r_null[t][l]),
                    ("planted_coord_bit_control", r_plant[t][l]),
                ] {
                    let acc = (acc_t.0 as f64) / (acc_t.1 as f64);
                    let z = (acc - 0.5) / (0.5 / (acc_t.1 as f64).sqrt());
                    p1_rung_rows.push(Panel1AggRow {
                        regime,
                        bits: b,
                        target: TARGET_NAMES[t],
                        learner: LEARNER_NAMES[l],
                        n_curves: p1_curves_per_rung,
                        n_test_total: acc_t.1,
                        mean_acc: acc,
                        mean_auc: acc_t.2 / (p1_curves_per_rung as f64),
                        z_vs_chance: z,
                    });
                }
            }
        }
    }

    let mut p1_comparisons: Vec<Panel1ComparisonRow> = Vec::new();
    let mut p1_min_pos_acc = 1.0f64;
    let mut p1_min_pos_z = f64::INFINITY;
    let mut p1_max_gen_abs_z = 0.0f64;
    let mut p1_max_abs_z_diff = 0.0f64;
    let mut p1_all_tost_pass = true;
    let mut p1_falsifier = false;

    for &(corr, tot, _) in &cof2_tot {
        let acc = (corr as f64) / (tot as f64);
        let z = (acc - 0.5) / (0.5 / (tot as f64).sqrt());
        p1_min_pos_acc = p1_min_pos_acc.min(acc);
        p1_min_pos_z = p1_min_pos_z.min(z);
    }

    for t in 0..3 {
        for l in 0..3 {
            let n_g = gen_tot[t][l].1 as f64;
            let n_n = null_tot[t][l].1 as f64;
            let n_p = plant_tot[t][l].1 as f64;
            let acc_g = (gen_tot[t][l].0 as f64) / n_g;
            let auc_g = gen_tot[t][l].2 / 24.0;
            let z_g = (acc_g - 0.5) / (0.5 / n_g.sqrt());
            let acc_n = (null_tot[t][l].0 as f64) / n_n;
            let auc_n = null_tot[t][l].2 / 24.0;
            let diff = acc_g - acc_n;
            let se_diff = ((acc_g * (1.0 - acc_g)) / n_g + (acc_n * (1.0 - acc_n)) / n_n).sqrt();
            let z_diff = if se_diff > 1e-12 { diff / se_diff } else { 0.0 };
            let ci90_lo = diff - 1.6448536 * se_diff;
            let ci90_hi = diff + 1.6448536 * se_diff;
            let tost_ok = ci90_lo > -0.015 && ci90_hi < 0.015;

            let acc_p = (plant_tot[t][l].0 as f64) / n_p;
            let z_p = (acc_p - 0.5) / (0.5 / n_p.sqrt());

            p1_min_pos_acc = p1_min_pos_acc.min(acc_p);
            p1_min_pos_z = p1_min_pos_z.min(z_p);
            p1_max_gen_abs_z = p1_max_gen_abs_z.max(z_g.abs());
            p1_max_abs_z_diff = p1_max_abs_z_diff.max(z_diff.abs());
            if !tost_ok {
                p1_all_tost_pass = false;
            }
            if z_g.abs() >= 3.0 && diff > 0.015 && z_diff >= 3.0 {
                p1_falsifier = true;
            }

            p1_comparisons.push(Panel1ComparisonRow {
                target: TARGET_NAMES[t],
                learner: LEARNER_NAMES[l],
                genuine_acc: acc_g,
                genuine_auc: auc_g,
                genuine_z: z_g,
                null_acc: acc_n,
                null_auc: auc_n,
                diff_acc: diff,
                z_diff,
                ci90_lo,
                ci90_hi,
                tost_equiv_1p5: tost_ok,
                pos_planted_acc: acc_p,
                pos_planted_z: z_p,
            });
        }
    }

    // =========================================================================
    // PANEL 2: Full Execution of EXP-ECDLP-9f7772 (48 fresh 12b..18b curves, 768 targets)
    // =========================================================================
    let p2_rungs: [u32; 4] = [12, 14, 16, 18];
    let p2_bl_lens: [u64; 4] = [2, 4, 8, 16];
    let p2_curves_per_rung = 12usize;
    let p2_targets_per_curve = 16usize;
    let p2_train_samples = 2048usize;
    let p2_beam_width = 8usize;
    let p2_bl_entries = 2048usize;

    let mut p2_curve_rng = Rng::new(2026122510);
    let mut p2_target_rng = Rng::new(2026122511);

    let mut p2_curves: Vec<Curve> = Vec::with_capacity(48);
    for &b in &p2_rungs {
        let min_ord = if b == 12 { 2200 } else { 1u64 << (b - 1) };
        p2_curves.extend(generate_prime_order_curves(
            b,
            p2_curves_per_rung,
            min_ord,
            &mut p2_curve_rng,
            &mut used_curves,
        ));
    }

    let mut p2_rows: Vec<Panel2RungArmRow> = Vec::new();
    let mut p2_total_solves = 0usize;
    let mut p2_total_verified = 0usize;
    let mut p2_rho_aa_max_drift = 0u64;
    let mut p2_total_beam_hits = 0usize;
    let mut p2_core_beam_hits = 0usize;
    let mut p2_ext_beam_hits = 0usize;
    let mut p2_total_beam_expected_chance = 0.0f64;
    let mut p2_min_beam_vs_rho_cold = f64::INFINITY;
    let mut p2_min_beam_vs_rho_amort = f64::INFINITY;
    let mut p2_min_beam_vs_bsgs_amort = f64::INFINITY;
    let mut p2_min_beam_vs_bl_online = f64::INFINITY;
    let mut p2_min_beam_vs_bl_amort = f64::INFINITY;
    let mut p2_falsifier = false;

    for (ri, &b) in p2_rungs.iter().enumerate() {
        let dp_len = p2_bl_lens[ri];
        // Per-arm accumulators for this rung (12 curves x 16 targets = 192 targets)
        // Arms: 0=beam8_hybrid, 1=rho, 2=rho_aa, 3=bsgs, 4=bernstein_lange
        let arm_names: [&str; 5] = [
            "exp_9f7772_beam8_hybrid",
            "cyclefree_pollard_rho",
            "cyclefree_pollard_rho_aa",
            "bsgs_plain",
            "bernstein_lange_advice",
        ];
        let mut verified = [0usize; 5];
        let mut beam_hits = [0usize; 5];
        let mut train_ops30_sum = [0.0f64; 5];
        let mut online_ops30_sum = [0.0f64; 5];
        let mut cold_ops30_sum = [0.0f64; 5];
        let mut amort_ops30_sum = [0.0f64; 5];
        let mut cold_ms_sum = [0.0f64; 5];
        let mut amort_ms_sum = [0.0f64; 5];
        let mut peak_table_sum = [0.0f64; 5];
        let mut chance_ceiling_sum = 0.0f64;

        for ci in 0..p2_curves_per_rung {
            let curve_idx = ri * p2_curves_per_rung + ci;
            let curve = &p2_curves[curve_idx];

            // Precompute per-curve structures (all ops & wall time strictly charged!)
            let train_seed = 2026122512u64 ^ ((curve_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
            let bl_seed = 2026122514u64 ^ ((curve_idx as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9));

            let model = Exp9f7772Model::train(curve, p2_train_samples, train_seed);
            let bsgs = BsgsTable::build(curve);
            let bl = BernsteinLangeTable::build(curve, p2_bl_entries, dp_len, bl_seed);

            // Sample 16 public targets Q = [x]P for this curve
            let mut targets = Vec::with_capacity(p2_targets_per_curve);
            for _ in 0..p2_targets_per_curve {
                let x_true = 1 + p2_target_rng.gen_range(curve.order - 1);
                let q = curve.scalar_mul(x_true, curve.gen);
                targets.push((x_true, q));
            }

            let m_f = p2_targets_per_curve as f64;
            for (ti, &(x_true, q)) in targets.iter().enumerate() {
                let rho_seed = 2026122513u64
                    ^ ((curve_idx as u64).wrapping_mul(1009))
                    ^ ((ti as u64).wrapping_mul(0x94D0_49BB_1331_11EB));

                // 0: EXP-ECDLP-9f7772 beam=8 hybrid
                let out_beam = model.solve_hybrid(curve, q, p2_beam_width, rho_seed);
                assert!(out_beam.verified && out_beam.x == x_true, "beam8 verify failed");
                let tr_ops = model.train_ops.ops30() as f64;
                let on_ops = out_beam.ops.ops30() as f64;
                verified[0] += usize::from(out_beam.verified);
                if out_beam.beam_hit {
                    beam_hits[0] += 1;
                    p2_total_beam_hits += 1;
                    if ci < 6 && ti < 8 {
                        p2_core_beam_hits += 1;
                    } else {
                        p2_ext_beam_hits += 1;
                    }
                }
                let q_prob = ((out_beam.beam_queries as f64) / (curve.order as f64)).min(1.0);
                chance_ceiling_sum += q_prob;
                p2_total_beam_expected_chance += q_prob;

                train_ops30_sum[0] += tr_ops;
                online_ops30_sum[0] += on_ops;
                cold_ops30_sum[0] += tr_ops + on_ops;
                amort_ops30_sum[0] += tr_ops / m_f + on_ops;
                cold_ms_sum[0] += model.train_wall_ms + out_beam.wall_ms;
                amort_ms_sum[0] += model.train_wall_ms / m_f + out_beam.wall_ms;
                peak_table_sum[0] += out_beam.peak_table_entries as f64;

                // 1: Cold W=16 Pollard rho
                let out_rho = solve_cyclefree_pollard_rho(curve, q, rho_seed);
                assert!(out_rho.verified && out_rho.x == x_true, "rho verify failed");
                let r_ops = out_rho.ops.ops30() as f64;
                verified[1] += usize::from(out_rho.verified);
                online_ops30_sum[1] += r_ops;
                cold_ops30_sum[1] += r_ops;
                amort_ops30_sum[1] += r_ops;
                cold_ms_sum[1] += out_rho.wall_ms;
                amort_ms_sum[1] += out_rho.wall_ms;
                peak_table_sum[1] += out_rho.peak_table_entries as f64;

                // 2: Pollard rho A/A determinism repeat
                let out_rho_aa = solve_cyclefree_pollard_rho(curve, q, rho_seed);
                assert!(out_rho_aa.verified && out_rho_aa.x == x_true, "rho_aa verify failed");
                let drift = out_rho.ops.ops30().abs_diff(out_rho_aa.ops.ops30());
                p2_rho_aa_max_drift = p2_rho_aa_max_drift.max(drift);
                let raa_ops = out_rho_aa.ops.ops30() as f64;
                verified[2] += usize::from(out_rho_aa.verified);
                online_ops30_sum[2] += raa_ops;
                cold_ops30_sum[2] += raa_ops;
                amort_ops30_sum[2] += raa_ops;
                cold_ms_sum[2] += out_rho_aa.wall_ms;
                amort_ms_sum[2] += out_rho_aa.wall_ms;
                peak_table_sum[2] += out_rho_aa.peak_table_entries as f64;

                // 3: BSGS plain
                let out_bsgs = bsgs.solve_online(curve, q);
                assert!(out_bsgs.verified && out_bsgs.x == x_true, "bsgs verify failed");
                let b_pre = bsgs.precomp_ops.ops30() as f64;
                let b_on = out_bsgs.ops.ops30() as f64;
                verified[3] += usize::from(out_bsgs.verified);
                train_ops30_sum[3] += b_pre;
                online_ops30_sum[3] += b_on;
                cold_ops30_sum[3] += b_pre + b_on;
                amort_ops30_sum[3] += b_pre / m_f + b_on;
                cold_ms_sum[3] += bsgs.precomp_wall_ms + out_bsgs.wall_ms;
                amort_ms_sum[3] += bsgs.precomp_wall_ms / m_f + out_bsgs.wall_ms;
                peak_table_sum[3] += out_bsgs.peak_table_entries as f64;

                // 4: Matched-memory (2,048-point) Bernstein-Lange advice
                let out_bl = bl.solve_online(curve, q, rho_seed);
                assert!(out_bl.verified && out_bl.x == x_true, "bernstein_lange verify failed");
                let bl_pre = bl.precomp_ops.ops30() as f64;
                let bl_on = out_bl.ops.ops30() as f64;
                verified[4] += usize::from(out_bl.verified);
                train_ops30_sum[4] += bl_pre;
                online_ops30_sum[4] += bl_on;
                cold_ops30_sum[4] += bl_pre + bl_on;
                amort_ops30_sum[4] += bl_pre / m_f + bl_on;
                cold_ms_sum[4] += bl.precomp_wall_ms + out_bl.wall_ms;
                amort_ms_sum[4] += bl.precomp_wall_ms / m_f + out_bl.wall_ms;
                peak_table_sum[4] += out_bl.peak_table_entries as f64;

                p2_total_solves += 5;
                p2_total_verified += usize::from(out_beam.verified)
                    + usize::from(out_rho.verified)
                    + usize::from(out_rho_aa.verified)
                    + usize::from(out_bsgs.verified)
                    + usize::from(out_bl.verified);
            }
        }

        let nt = (p2_curves_per_rung * p2_targets_per_curve) as f64;
        let rho_cold = cold_ops30_sum[1] / nt;
        let rho_amort = amort_ops30_sum[1] / nt;
        let beam_cold = cold_ops30_sum[0] / nt;
        let beam_amort = amort_ops30_sum[0] / nt;
        let beam_online = online_ops30_sum[0] / nt;
        let bsgs_amort = amort_ops30_sum[3] / nt;
        let bl_online = online_ops30_sum[4] / nt;
        let bl_amort = amort_ops30_sum[4] / nt;

        p2_min_beam_vs_rho_cold = p2_min_beam_vs_rho_cold.min(beam_cold / rho_cold);
        p2_min_beam_vs_rho_amort = p2_min_beam_vs_rho_amort.min(beam_amort / rho_amort);
        p2_min_beam_vs_bsgs_amort = p2_min_beam_vs_bsgs_amort.min(beam_amort / bsgs_amort);
        p2_min_beam_vs_bl_online = p2_min_beam_vs_bl_online.min(beam_online / bl_online.max(1.0));
        p2_min_beam_vs_bl_amort = p2_min_beam_vs_bl_amort.min(beam_amort / bl_amort);

        if beam_amort / rho_amort < 0.95
            || beam_amort / bsgs_amort < 1.0
            || beam_amort / bl_amort < 1.0
            || beam_online / bl_online.max(1.0) < 1.0
        {
            p2_falsifier = true;
        }

        for a in 0..5 {
            p2_rows.push(Panel2RungArmRow {
                bits: b,
                arm: arm_names[a],
                n_curves: p2_curves_per_rung,
                n_targets: p2_curves_per_rung * p2_targets_per_curve,
                verified: verified[a],
                beam_hits: beam_hits[a],
                beam_hit_rate: (beam_hits[a] as f64) / nt,
                beam_chance_ceiling: if a == 0 { chance_ceiling_sum / nt } else { 0.0 },
                mean_train_ops30: train_ops30_sum[a] / nt,
                mean_online_ops30: online_ops30_sum[a] / nt,
                mean_cold_ops30: cold_ops30_sum[a] / nt,
                mean_amort_ops30: amort_ops30_sum[a] / nt,
                mean_cold_wall_ms: cold_ms_sum[a] / nt,
                mean_amort_wall_ms: amort_ms_sum[a] / nt,
                mean_peak_table: peak_table_sum[a] / nt,
                ratio_cold_vs_rho: (cold_ops30_sum[a] / nt) / rho_cold,
                ratio_amort_vs_rho: (amort_ops30_sum[a] / nt) / rho_amort,
            });
        }
    }

    // Binomial z-score of total beam hits vs query-count chance ceiling
    let p2_beam_chance_rate = p2_total_beam_expected_chance / 768.0;
    let p2_beam_sd = (p2_total_beam_expected_chance * (1.0 - p2_beam_chance_rate)).sqrt().max(1.0);
    let p2_beam_hit_z = ((p2_total_beam_hits as f64) - p2_total_beam_expected_chance) / p2_beam_sd;
    if p2_beam_hit_z >= 3.0 {
        p2_falsifier = true;
    }

    // =========================================================================
    // PANEL 3: Latent-Linearization Reconstruction Test (IDEA-20260806-94676a)
    // =========================================================================
    let mut p3_split_rng = Rng::new(2026122520);
    let mut p3_enc_rng = Rng::new(2026122521);
    let p3_scramble_base = 2026122522u64;
    let p3_n_train = 1024usize;
    let p3_n_test = 1024usize;

    // Select first 3 curves from each of the 4 Panel 2 rungs (12b, 14b, 16b, 18b) = 12 curves
    let mut p3_curves: Vec<Curve> = Vec::with_capacity(12);
    for ri in 0..4 {
        for ci in 0..3 {
            p3_curves.push(p2_curves[ri * p2_curves_per_rung + ci]);
        }
    }

    let regime_names: [&str; 4] = [
        "planted_additive_control",
        "planted_torus_control",
        "genuine_prime_order",
        "scrambled_group_null",
    ];
    let encoder_names: [&str; 3] = ["mlp_unpenalized", "mlp_varnorm", "ridge_spectral"];

    let mut p3_rows: Vec<Panel3AggRow> = Vec::new();
    let mut p3_pos_add_min_r2 = 1.0f64;
    let mut p3_pos_torus_min_r2 = 1.0f64;
    let mut p3_max_gen_r2_add = f64::NEG_INFINITY;
    let mut p3_max_gen_r2_corr = 0.0f64;
    let mut p3_gen_unpen_std = 0.0f64;
    let mut p3_null_max_r2_corr = 0.0f64;
    let mut p3_falsifier = false;

    // Store genuine vs scrambled per encoder to check falsifier gap
    let mut gen_enc_corr = [0.0f64; 3];
    let mut null_enc_corr = [0.0f64; 3];
    let mut gen_enc_add = [0.0f64; 3];

    for (reg_idx, &reg_name) in regime_names.iter().enumerate() {
        let mut sums = [(0.0f64, 0.0f64, 0.0f64, 0.0f64); 3];
        for (ci, curve) in p3_curves.iter().enumerate() {
            // Strictly disjoint random logarithm pools in [1, N/4) so a+b < N/2 < p (zero wraparound on additive control).
            let q4 = (curve.order / 4).max(128);
            let pool_sz = ((q4 as usize).saturating_sub(4) / 2).min(512);
            let (tr_pool, te_pool) = sample_disjoint_scalars(q4, pool_sz, pool_sz, &mut p3_split_rng);
            let sc_seed = p3_scramble_base ^ ((ci as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
            let train_ds = build_pair_dataset(curve, p3_n_train, reg_idx, &tr_pool, sc_seed, &mut p3_split_rng);
            let test_ds = build_pair_dataset(curve, p3_n_test, reg_idx, &te_pool, sc_seed, &mut p3_split_rng);

            if reg_idx == 1 {
                // Planted torus rotation control: evaluate exact bilinear 2D character rotation linearization
                let m = eval_torus_rotation_control(&train_ds, &test_ds);
                for slot in &mut sums {
                    slot.0 += m.train_r2_add;
                    slot.1 += m.test_r2_add;
                    slot.2 += m.test_r2_corr;
                    slot.3 += m.test_output_std;
                }
            } else {
                // Encoder 0: mlp_unpenalized (pure ||phi(A+B) - phi(A) - phi(B)||^2)
                let m0 = fit_eval_mlp_encoder(
                    &train_ds,
                    &test_ds,
                    MlpEncoderCfg { hidden: 32, epochs: 30, lr_max: 0.05, lr_min: 0.001, var_reg_weight: 0.0 },
                    &mut p3_enc_rng,
                );
                // Encoder 1: mlp_varnorm (variance-regularized non-degenerate additivity)
                let m1 = fit_eval_mlp_encoder(
                    &train_ds,
                    &test_ds,
                    MlpEncoderCfg { hidden: 32, epochs: 30, lr_max: 0.05, lr_min: 0.001, var_reg_weight: 2.0 },
                    &mut p3_enc_rng,
                );
                // Encoder 2: ridge_spectral (exact generalized-eigenvalue linear encoder)
                let m2 = fit_eval_ridge_spectral(&train_ds, &test_ds, 1e-2);
                for (enc, m) in [m0, m1, m2].iter().enumerate() {
                    sums[enc].0 += m.train_r2_add;
                    sums[enc].1 += m.test_r2_add;
                    sums[enc].2 += m.test_r2_corr;
                    sums[enc].3 += m.test_output_std;
                }
            }
        }

        let nc = p3_curves.len() as f64;
        for enc in 0..3 {
            let tr_r2 = sums[enc].0 / nc;
            let te_r2 = sums[enc].1 / nc;
            let te_corr = sums[enc].2 / nc;
            let te_std = sums[enc].3 / nc;

            if reg_idx == 0 && enc >= 1 {
                p3_pos_add_min_r2 = p3_pos_add_min_r2.min(te_r2);
            }
            if reg_idx == 1 {
                p3_pos_torus_min_r2 = p3_pos_torus_min_r2.min(te_r2);
            }
            if reg_idx == 2 {
                gen_enc_corr[enc] = te_corr;
                gen_enc_add[enc] = te_r2;
                p3_max_gen_r2_add = p3_max_gen_r2_add.max(te_r2);
                p3_max_gen_r2_corr = p3_max_gen_r2_corr.max(te_corr);
                if enc == 0 {
                    p3_gen_unpen_std = te_std;
                }
            }
            if reg_idx == 3 {
                null_enc_corr[enc] = te_corr;
                p3_null_max_r2_corr = p3_null_max_r2_corr.max(te_corr);
            }

            p3_rows.push(Panel3AggRow {
                regime: reg_name,
                encoder: encoder_names[enc],
                n_curves: p3_curves.len(),
                mean_train_r2_add: tr_r2,
                mean_test_r2_add: te_r2,
                mean_test_r2_corr: te_corr,
                mean_test_std: te_std,
            });
        }
    }

    for enc in 0..3 {
        if (gen_enc_add[enc] > 0.05 || gen_enc_corr[enc] > 0.05)
            && (gen_enc_corr[enc] - null_enc_corr[enc]) > 0.03
        {
            p3_falsifier = true;
        }
    }

    let elapsed_s = total_t0.elapsed().as_secs_f64();
    let falsifier_triggered = p1_falsifier || p2_falsifier || p3_falsifier;

    // Emit clean structured JSON
    let mut json = String::with_capacity(64 * 1024);
    json.push_str("{\n");
    json.push_str("  \"experiment\": \"ML-LEARNABILITY-BEAM-AUDIT-20261225\",\n");
    json.push_str("  \"atlas_lead\": \"LEAD-EXO-ml-learned-models\",\n");
    json.push_str("  \"experiment_ref\": \"EXP-ECDLP-9f7772\",\n");
    json.push_str("  \"idea_ref\": \"IDEA-20260806-94676a\",\n");
    json.push_str("  \"hypothesis_refs\": [\"H-ECDLP-77fa7c\", \"H-ECDLP-15dc5f\"],\n");
    json.push_str(&format!("  \"elapsed_s\": {},\n", fmt_f64(elapsed_s)));
    json.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));
    json.push_str(&format!("  \"panel1_falsifier\": {},\n", p1_falsifier));
    json.push_str(&format!("  \"panel2_falsifier\": {},\n", p2_falsifier));
    json.push_str(&format!("  \"panel3_falsifier\": {},\n", p3_falsifier));

    // Top-level summary metrics matching experiment.yaml
    json.push_str(&format!("  \"panel1_prime_curves\": {},\n", p1_prime_curves.len()));
    json.push_str(&format!("  \"panel1_cofactor2_curves\": {},\n", p1_cof2_curves.len()));
    json.push_str(&format!("  \"panel1_min_pos_control_acc\": {},\n", fmt_f64(p1_min_pos_acc)));
    json.push_str(&format!("  \"panel1_min_pos_control_z\": {},\n", fmt_f64(p1_min_pos_z)));
    json.push_str(&format!("  \"panel1_max_genuine_abs_z\": {},\n", fmt_f64(p1_max_gen_abs_z)));
    json.push_str(&format!("  \"panel1_max_abs_z_diff\": {},\n", fmt_f64(p1_max_abs_z_diff)));
    json.push_str(&format!("  \"panel1_all_tost_pass\": {},\n", p1_all_tost_pass));

    json.push_str(&format!("  \"panel2_curves\": {},\n", p2_curves.len()));
    json.push_str("  \"panel2_targets\": 768,\n");
    json.push_str("  \"panel2_core_targets\": 192,\n");
    json.push_str("  \"panel2_extension_targets\": 576,\n");
    json.push_str(&format!("  \"panel2_total_solves\": {},\n", p2_total_solves));
    json.push_str(&format!("  \"panel2_total_verified\": {},\n", p2_total_verified));
    json.push_str(&format!(
        "  \"panel2_exact_recovery_rate\": {},\n",
        fmt_f64((p2_total_verified as f64) / (p2_total_solves as f64))
    ));
    json.push_str(&format!("  \"panel2_rho_aa_max_drift\": {},\n", p2_rho_aa_max_drift));
    json.push_str(&format!("  \"panel2_total_beam_hits\": {},\n", p2_total_beam_hits));
    json.push_str(&format!("  \"panel2_core_beam_hits\": {},\n", p2_core_beam_hits));
    json.push_str(&format!("  \"panel2_extension_beam_hits\": {},\n", p2_ext_beam_hits));
    json.push_str(&format!(
        "  \"panel2_expected_chance_beam_hits\": {},\n",
        fmt_f64(p2_total_beam_expected_chance)
    ));
    json.push_str(&format!("  \"panel2_beam_hit_z\": {},\n", fmt_f64(p2_beam_hit_z)));
    json.push_str(&format!(
        "  \"panel2_min_beam_vs_rho_cold_ops30\": {},\n",
        fmt_f64(p2_min_beam_vs_rho_cold)
    ));
    json.push_str(&format!(
        "  \"panel2_min_beam_vs_rho_amort_ops30\": {},\n",
        fmt_f64(p2_min_beam_vs_rho_amort)
    ));
    json.push_str(&format!(
        "  \"panel2_min_beam_vs_bsgs_amort_ops30\": {},\n",
        fmt_f64(p2_min_beam_vs_bsgs_amort)
    ));
    json.push_str(&format!(
        "  \"panel2_min_beam_vs_bl_online_ops30\": {},\n",
        fmt_f64(p2_min_beam_vs_bl_online)
    ));
    json.push_str(&format!(
        "  \"panel2_min_beam_vs_bl_amort_ops30\": {},\n",
        fmt_f64(p2_min_beam_vs_bl_amort)
    ));

    json.push_str(&format!("  \"panel3_curves\": {},\n", p3_curves.len()));
    json.push_str(&format!("  \"panel3_pos_additive_min_r2\": {},\n", fmt_f64(p3_pos_add_min_r2)));
    json.push_str(&format!("  \"panel3_pos_torus_min_r2\": {},\n", fmt_f64(p3_pos_torus_min_r2)));
    json.push_str(&format!("  \"panel3_max_genuine_heldout_r2_add\": {},\n", fmt_f64(p3_max_gen_r2_add)));
    json.push_str(&format!("  \"panel3_max_genuine_heldout_r2_corr\": {},\n", fmt_f64(p3_max_gen_r2_corr)));
    json.push_str(&format!("  \"panel3_genuine_unpenalized_std\": {},\n", fmt_f64(p3_gen_unpen_std)));
    json.push_str(&format!("  \"panel3_max_null_heldout_r2_corr\": {},\n", fmt_f64(p3_null_max_r2_corr)));

    // Panel 1 cofactor-2 aggregate rows
    json.push_str("  \"panel1_cofactor2_summary\": [\n");
    for l in 0..3 {
        let acc = (cof2_tot[l].0 as f64) / (cof2_tot[l].1 as f64);
        let auc = cof2_tot[l].2 / 24.0;
        let z = (acc - 0.5) / (0.5 / (cof2_tot[l].1 as f64).sqrt());
        let comma = if l + 1 < 3 { "," } else { "" };
        json.push_str(&format!(
            "    {{\"learner\": \"{}\", \"target\": \"lsb\", \"n_curves\": 24, \"n_test_total\": {}, \"acc\": {}, \"auc\": {}, \"z\": {}}}{}\n",
            LEARNER_NAMES[l], cof2_tot[l].1, fmt_f64(acc), fmt_f64(auc), fmt_f64(z), comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 1 learner-target comparison rows
    json.push_str("  \"panel1_comparisons\": [\n");
    for (idx, r) in p1_comparisons.iter().enumerate() {
        let comma = if idx + 1 < p1_comparisons.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"target\": \"{}\", \"learner\": \"{}\", \"genuine_acc\": {}, \"genuine_auc\": {}, \"genuine_z\": {}, \"null_acc\": {}, \"null_auc\": {}, \"diff_acc\": {}, \"z_diff\": {}, \"ci90_lo\": {}, \"ci90_hi\": {}, \"tost_equiv_1p5\": {}, \"pos_planted_acc\": {}, \"pos_planted_z\": {}}}{}\n",
            r.target, r.learner, fmt_f64(r.genuine_acc), fmt_f64(r.genuine_auc), fmt_f64(r.genuine_z),
            fmt_f64(r.null_acc), fmt_f64(r.null_auc), fmt_f64(r.diff_acc), fmt_f64(r.z_diff),
            fmt_f64(r.ci90_lo), fmt_f64(r.ci90_hi), r.tost_equiv_1p5,
            fmt_f64(r.pos_planted_acc), fmt_f64(r.pos_planted_z), comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 1 rung rows
    json.push_str("  \"panel1_rung_rows\": [\n");
    for (idx, r) in p1_rung_rows.iter().enumerate() {
        let comma = if idx + 1 < p1_rung_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"regime\": \"{}\", \"bits\": {}, \"target\": \"{}\", \"learner\": \"{}\", \"n_curves\": {}, \"n_test_total\": {}, \"mean_acc\": {}, \"mean_auc\": {}, \"z_vs_chance\": {}}}{}\n",
            r.regime, r.bits, r.target, r.learner, r.n_curves, r.n_test_total,
            fmt_f64(r.mean_acc), fmt_f64(r.mean_auc), fmt_f64(r.z_vs_chance), comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 2 rung-arm rows
    json.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2_rows.iter().enumerate() {
        let comma = if idx + 1 < p2_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"arm\": \"{}\", \"n_curves\": {}, \"n_targets\": {}, \"verified\": {}, \"beam_hits\": {}, \"beam_hit_rate\": {}, \"beam_chance_ceiling\": {}, \"mean_train_ops30\": {}, \"mean_online_ops30\": {}, \"mean_cold_ops30\": {}, \"mean_amort_ops30\": {}, \"mean_cold_wall_ms\": {}, \"mean_amort_wall_ms\": {}, \"mean_peak_table\": {}, \"ratio_cold_vs_rho\": {}, \"ratio_amort_vs_rho\": {}}}{}\n",
            r.bits, r.arm, r.n_curves, r.n_targets, r.verified, r.beam_hits,
            fmt_f64(r.beam_hit_rate), fmt_f64(r.beam_chance_ceiling),
            fmt_f64(r.mean_train_ops30), fmt_f64(r.mean_online_ops30),
            fmt_f64(r.mean_cold_ops30), fmt_f64(r.mean_amort_ops30),
            fmt_f64(r.mean_cold_wall_ms), fmt_f64(r.mean_amort_wall_ms),
            fmt_f64(r.mean_peak_table), fmt_f64(r.ratio_cold_vs_rho),
            fmt_f64(r.ratio_amort_vs_rho), comma
        ));
    }
    json.push_str("  ],\n");

    // Panel 3 aggregate rows
    json.push_str("  \"panel3_rows\": [\n");
    for (idx, r) in p3_rows.iter().enumerate() {
        let comma = if idx + 1 < p3_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"regime\": \"{}\", \"encoder\": \"{}\", \"n_curves\": {}, \"mean_train_r2_add\": {}, \"mean_test_r2_add\": {}, \"mean_test_r2_corr\": {}, \"mean_test_std\": {}}}{}\n",
            r.regime, r.encoder, r.n_curves, fmt_f64(r.mean_train_r2_add),
            fmt_f64(r.mean_test_r2_add), fmt_f64(r.mean_test_r2_corr),
            fmt_f64(r.mean_test_std), comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }
    fs::write(&out_path, &json).expect("failed to write measurements.json");

    println!("ML-LEARNABILITY-BEAM-AUDIT-20261225 completed in {:.3}s -> {}", elapsed_s, out_path);
    println!(
        "Panel 1: min_pos_acc={:.4} (z={:.1}), max_gen_|z|={:.2}, max_|z_diff|={:.2}, all_tost_pass={}",
        p1_min_pos_acc, p1_min_pos_z, p1_max_gen_abs_z, p1_max_abs_z_diff, p1_all_tost_pass
    );
    println!(
        "Panel 2: {}/{} verified, rho_aa_drift={}, beam_hits={}/768 (expected_chance={:.2}, z={:.2}), min_beam/rho_amort={:.2}x, min_beam/bsgs_amort={:.2}x, min_beam/bl_amort={:.2}x",
        p2_total_verified, p2_total_solves, p2_rho_aa_max_drift, p2_total_beam_hits,
        p2_total_beam_expected_chance, p2_beam_hit_z,
        p2_min_beam_vs_rho_amort, p2_min_beam_vs_bsgs_amort, p2_min_beam_vs_bl_amort
    );
    println!(
        "Panel 3: pos_add_min_r2={:.4}, pos_torus_min_r2={:.4}, max_gen_r2_add={:.4}, max_gen_r2_corr={:.4}, gen_unpen_std={:.4}",
        p3_pos_add_min_r2, p3_pos_torus_min_r2, p3_max_gen_r2_add, p3_max_gen_r2_corr, p3_gen_unpen_std
    );
    println!("falsifier_triggered={}", falsifier_triggered);
}

#[cfg(test)]
mod tests {
    use super::*;
    use ec::{is_prime_u64, legendre_symbol, Point};

    #[test]
    fn test_curve_generation_and_batch_add() {
        let mut rng = Rng::new(42);
        let mut used = HashSet::new();
        let curves = generate_prime_order_curves(12, 2, 2200, &mut rng, &mut used);
        for c in &curves {
            assert!(is_prime_u64(c.p));
            assert!(is_prime_u64(c.order));
            assert!(c.order >= 2200 && c.order < 4096);
            assert_eq!(c.scalar_mul(c.order, c.gen), Point::Inf);
            let p2 = c.scalar_mul(7, c.gen);
            let p3 = c.scalar_mul(19, c.gen);
            let pairs = [(c.gen, p2), (p2, p3), (p3, c.neg(p3))];
            let mut out = [Point::Inf; 3];
            let mut cnt = ec::OpCounter::default();
            c.batch_add_counted(&pairs, &mut out, &mut cnt);
            assert_eq!(out[0], c.scalar_mul(8, c.gen));
            assert_eq!(out[1], c.scalar_mul(26, c.gen));
            assert_eq!(out[2], Point::Inf);
        }
    }

    #[test]
    fn test_cofactor2_legendre_homomorphism() {
        let mut rng = Rng::new(1337);
        let curves = generate_cofactor2_legendre_curves(12, 2, 2200, &mut rng);
        for c in &curves {
            assert_eq!(c.order % 2, 0);
            assert!(is_prime_u64(c.order / 2));
            for k in 1..64u64 {
                if let Point::Affine(xk, _) = c.scalar_mul(k, c.gen) {
                    let expected = if (k & 1) == 1 { -1 } else { 1 };
                    assert_eq!(legendre_symbol(xk, c.p), expected);
                }
            }
        }
    }

    #[test]
    fn test_ml_learners_detect_cofactor2_positive_control() {
        let mut rng = Rng::new(777);
        let curves = generate_cofactor2_legendre_curves(12, 1, 2200, &mut rng);
        let c = &curves[0];
        let (tr_k, te_k) = sample_disjoint_scalars(c.order, 512, 512, &mut rng);
        let (x_tr_raw, y_tr) = build_dataset(c, &tr_k, 0, false);
        let (x_te_raw, y_te) = build_dataset(c, &te_k, 0, false);
        let (x_tr, x_te) = standardize(&x_tr_raw, &x_te_raw);
        for l in 0..3 {
            let probs = run_learner(l, &x_tr, &y_tr, &x_te, &mut rng);
            let (acc, auc, _) = eval_binary(&probs, &y_te);
            assert!(acc >= 0.98, "learner {l} failed cofactor-2 positive control: acc={acc}");
            assert!(auc >= 0.99, "learner {l} low AUC on positive control: auc={auc}");
        }
    }

    #[test]
    fn test_panel2_all_solvers_exact() {
        let mut rng = Rng::new(999);
        let mut used = HashSet::new();
        let curves = generate_prime_order_curves(12, 1, 2200, &mut rng, &mut used);
        let c = &curves[0];
        let x_true = 1357u64 % (c.order - 1) + 1;
        let q = c.scalar_mul(x_true, c.gen);

        let r1 = solve_cyclefree_pollard_rho(c, q, 12345);
        let r2 = solve_cyclefree_pollard_rho(c, q, 12345);
        assert!(r1.verified && r1.x == x_true);
        assert_eq!(r1.ops.ops30(), r2.ops.ops30());

        let bsgs = BsgsTable::build(c);
        let b_out = bsgs.solve_online(c, q);
        assert!(b_out.verified && b_out.x == x_true);

        let bl = BernsteinLangeTable::build(c, 512, 2, 54321);
        let bl_out = bl.solve_online(c, q, 12345);
        assert!(bl_out.verified && bl_out.x == x_true);

        let model = Exp9f7772Model::train(c, 256, 77777);
        let m_out = model.solve_hybrid(c, q, 8, 12345);
        assert!(m_out.verified && m_out.x == x_true);
    }

    #[test]
    fn test_panel3_positive_controls_converge() {
        let mut rng = Rng::new(2026);
        let mut used = HashSet::new();
        let curves = generate_prime_order_curves(14, 1, 8192, &mut rng, &mut used);
        let c = &curves[0];
        let q4 = c.order / 4;
        let (tr_pool, te_pool) = sample_disjoint_scalars(q4, 512, 512, &mut rng);

        let tr_add = build_pair_dataset(c, 1024, 0, &tr_pool, 11, &mut rng);
        let te_add = build_pair_dataset(c, 1024, 0, &te_pool, 11, &mut rng);
        let m_ridge = fit_eval_ridge_spectral(&tr_add, &te_add, 1e-2);
        let m_mlp = fit_eval_mlp_encoder(
            &tr_add,
            &te_add,
            MlpEncoderCfg { hidden: 32, epochs: 30, lr_max: 0.05, lr_min: 0.001, var_reg_weight: 2.0 },
            &mut rng,
        );
        assert!(m_ridge.test_r2_add > 0.99, "ridge failed additive control: {:?}", m_ridge);
        assert!(m_mlp.test_r2_add > 0.99, "mlp_varnorm failed additive control: {:?}", m_mlp);

        let tr_tor = build_pair_dataset(c, 512, 1, &tr_pool, 11, &mut rng);
        let te_tor = build_pair_dataset(c, 512, 1, &te_pool, 11, &mut rng);
        let m_tor = eval_torus_rotation_control(&tr_tor, &te_tor);
        assert!(m_tor.test_r2_add > 0.99, "torus control failed: {:?}", m_tor);
    }
}
