//! Panel 3 — Core Cold Prime-Field E(F_p) Audit:
//! 3A. Exact HVZK Transcript Indistinguishability (14,000 real vs 14,000 secret-free simulated
//!     across 28 prime-order curves 12b..18b), zero mutual information MI_bc vs leaky-nonce control.
//! 3B. Bulletproofs Folding Scalar-Homomorphism Invariance (2,800 challenges across 28 curves).

use crate::ec::{add_mod, inv_mod, mul_mod, sub_mod, Curve, OpCounter, Point};
use crate::lll::{hnp_lattice_short_vector_ratio, HnpSignature};
use crate::panel1::schnorr_verify;
use crate::prng::SplitMix64;
use crate::stats::{chi2_per_df_uniform, mutual_info_bc, roc_auc};

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub real_total: usize,
    pub real_valid: usize,
    pub sim_total: usize,
    pub sim_valid: usize,
    pub hvzk_auc_rx: f64,
    pub hvzk_auc_c: f64,
    pub hvzk_auc_s: f64,
    pub hvzk_auc_combined: f64,
    pub hvzk_auc_worst_dev: f64,
    pub hvzk_mi_bc_s_ck: f64,
    pub hvzk_mi_bc_rx_k: f64,
    pub hvzk_mi_bc_s_k: f64,
    pub leaky_total: usize,
    pub leaky_valid: usize,
    pub leaky_mi_bc_s_ck: f64,
    pub leaky_auc_residual: f64,
    pub leaky_auc_keyfree_hnp: f64,
    pub leaky_mean_hnp_sv_ratio: f64,
    pub sim_mean_hnp_sv_ratio: f64,
    pub folding_total: usize,
    pub folding_exact_verified: usize,
    pub folding_chi2_df_kfold: f64,
    pub folding_chi2_df_qfold_x: f64,
    pub folding_mean_min_dist: f64,
}

#[inline]
fn point_x_norm(pt: Point, p: u64) -> f64 {
    match pt {
        Point::Inf => 0.0,
        Point::Aff(x, _) => (x as f64) / (p as f64),
    }
}

#[inline]
fn bin_idx(val: u64, bound: u64, bins: usize) -> usize {
    let idx = (((val as u128) * (bins as u128)) / (bound as u128)) as usize;
    idx.min(bins - 1)
}

pub fn run_panel3(
    core_curves: &[Curve],
    rng_hvzk: &mut SplitMix64,
    rng_leaky: &mut SplitMix64,
    rng_fold: &mut SplitMix64,
) -> Panel3Report {
    let per_curve = 500usize;
    let bins = 16usize;
    let leak_bits_l = 6u32;

    let total_expected = core_curves.len() * per_curve;

    let mut real_valid = 0usize;
    let mut sim_valid = 0usize;
    let mut real_rx = Vec::with_capacity(total_expected);
    let mut real_c = Vec::with_capacity(total_expected);
    let mut real_s = Vec::with_capacity(total_expected);
    let mut real_comb = Vec::with_capacity(total_expected);

    let mut sim_rx = Vec::with_capacity(total_expected);
    let mut sim_c = Vec::with_capacity(total_expected);
    let mut sim_s = Vec::with_capacity(total_expected);
    let mut sim_comb = Vec::with_capacity(total_expected);

    let mut real_s_bins = Vec::with_capacity(total_expected);
    let mut real_ck_bins = Vec::with_capacity(total_expected);
    let mut real_rx_bins = Vec::with_capacity(total_expected);
    let mut real_k_bins = Vec::with_capacity(total_expected);

    let mut leaky_valid = 0usize;
    let mut leaky_s_bins = Vec::with_capacity(total_expected);
    let mut leaky_ck_bins = Vec::with_capacity(total_expected);
    let mut leaky_res_scores = Vec::with_capacity(total_expected);
    let mut sim_res_scores = Vec::with_capacity(total_expected);

    let mut leaky_hnp_sv_scores = Vec::with_capacity(core_curves.len() * 4);
    let mut sim_hnp_sv_scores = Vec::with_capacity(core_curves.len() * 4);

    for curve in core_curves {
        let n = curve.n;
        let b_bound = (n >> leak_bits_l).max(2);

        // 3A: 500 real + 500 secret-free simulated + 500 leaky-nonce transcripts per curve
        for _ in 0..per_curve {
            let k = rng_hvzk.gen_nonzero(n);
            let q = curve.scalar_mul(k, curve.g);

            // Real honest transcript: r <- F_N, R = [r]G, c <- F_N, s = r + c*k mod N
            let r = rng_hvzk.gen_range(n);
            let c = rng_hvzk.gen_range(n);
            let r_pt = curve.scalar_mul(r, curve.g);
            let ck = mul_mod(c, k, n);
            let s = add_mod(r, ck, n);
            let mut vops = OpCounter::default();
            if schnorr_verify(curve, q, r_pt, c, s, &mut vops) {
                real_valid += 1;
            }
            let rx_f = point_x_norm(r_pt, curve.p);
            let c_f = (c as f64) / (n as f64);
            let s_f = (s as f64) / (n as f64);
            real_rx.push(rx_f);
            real_c.push(c_f);
            real_s.push(s_f);
            real_comb.push(rx_f + s_f - c_f);

            let rx_u = match r_pt {
                Point::Inf => 0,
                Point::Aff(x, _) => x,
            };
            real_s_bins.push(bin_idx(s, n, bins));
            real_ck_bins.push(bin_idx(ck, n, bins));
            real_rx_bins.push(bin_idx(rx_u, curve.p, bins));
            real_k_bins.push(bin_idx(k, n, bins));

            // Secret-free simulated transcript: c_s, s_s <- F_N, R_s = [s_s]G - [c_s]Q
            let c_s = rng_hvzk.gen_range(n);
            let s_s = rng_hvzk.gen_range(n);
            let sg = curve.scalar_mul(s_s, curve.g);
            let cq = curve.scalar_mul(c_s, q);
            let r_sim = curve.add(sg, curve.neg(cq));
            let mut vops_s = OpCounter::default();
            if schnorr_verify(curve, q, r_sim, c_s, s_s, &mut vops_s) {
                sim_valid += 1;
            }
            let rx_sf = point_x_norm(r_sim, curve.p);
            let c_sf = (c_s as f64) / (n as f64);
            let s_sf = (s_s as f64) / (n as f64);
            sim_rx.push(rx_sf);
            sim_c.push(c_sf);
            sim_s.push(s_sf);
            sim_comb.push(rx_sf + s_sf - c_sf);

            // Residual score (s - c*k mod N)/N for simulated transcript (uniform on [0, 1))
            let sim_res = sub_mod(s_s, mul_mod(c_s, k, n), n);
            sim_res_scores.push((sim_res as f64) / (n as f64));

            // Calibrated leaky-nonce positive control: 0 <= r_leak < N / 2^6
            let r_leak = rng_leaky.gen_range(b_bound);
            let c_leak = rng_leaky.gen_range(n);
            let r_leak_pt = curve.scalar_mul(r_leak, curve.g);
            let ck_leak = mul_mod(c_leak, k, n);
            let s_leak = add_mod(r_leak, ck_leak, n);
            let mut vops_l = OpCounter::default();
            if schnorr_verify(curve, q, r_leak_pt, c_leak, s_leak, &mut vops_l) {
                leaky_valid += 1;
            }
            leaky_s_bins.push(bin_idx(s_leak, n, bins));
            leaky_ck_bins.push(bin_idx(ck_leak, n, bins));
            let leak_res = sub_mod(s_leak, ck_leak, n);
            leaky_res_scores.push((leak_res as f64) / (n as f64));
        }

        // Key-free multi-transcript HNP short-vector distinguisher (4 leaky vs 4 simulated batches of m=10)
        for _ in 0..4 {
            let k_batch = rng_leaky.gen_nonzero(n);
            let q_batch = curve.scalar_mul(k_batch, curve.g);
            let mut leaky_sigs = Vec::with_capacity(10);
            let mut sim_sigs = Vec::with_capacity(10);
            for _ in 0..10 {
                let r_l = rng_leaky.gen_range(b_bound);
                let c_l = rng_leaky.gen_nonzero(n);
                let r_pt = curve.scalar_mul(r_l, curve.g);
                let s_l = add_mod(r_l, mul_mod(c_l, k_batch, n), n);
                leaky_sigs.push(HnpSignature {
                    r_point: r_pt,
                    c: c_l,
                    s: s_l,
                });

                let c_s = rng_leaky.gen_nonzero(n);
                let s_s = rng_leaky.gen_range(n);
                let r_s = curve.add(
                    curve.scalar_mul(s_s, curve.g),
                    curve.neg(curve.scalar_mul(c_s, q_batch)),
                );
                sim_sigs.push(HnpSignature {
                    r_point: r_s,
                    c: c_s,
                    s: s_s,
                });
            }
            leaky_hnp_sv_scores.push(hnp_lattice_short_vector_ratio(n, &leaky_sigs, leak_bits_l, 20_000));
            sim_hnp_sv_scores.push(hnp_lattice_short_vector_ratio(n, &sim_sigs, leak_bits_l, 20_000));
        }
    }

    let hvzk_auc_rx = roc_auc(&real_rx, &sim_rx);
    let hvzk_auc_c = roc_auc(&real_c, &sim_c);
    let hvzk_auc_s = roc_auc(&real_s, &sim_s);
    let hvzk_auc_combined = roc_auc(&real_comb, &sim_comb);
    let hvzk_auc_worst_dev = [hvzk_auc_rx, hvzk_auc_c, hvzk_auc_s, hvzk_auc_combined]
        .iter()
        .map(|&a| (a - 0.5).abs())
        .fold(0.0f64, f64::max);

    let hvzk_mi_bc_s_ck = mutual_info_bc(&real_s_bins, &real_ck_bins, bins);
    let hvzk_mi_bc_rx_k = mutual_info_bc(&real_rx_bins, &real_k_bins, bins);
    let hvzk_mi_bc_s_k = mutual_info_bc(&real_s_bins, &real_k_bins, bins);

    let leaky_mi_bc_s_ck = mutual_info_bc(&leaky_s_bins, &leaky_ck_bins, bins);
    // Smaller residual => leaky, so AUC(sim_res > leaky_res)
    let leaky_auc_residual = roc_auc(&sim_res_scores, &leaky_res_scores);
    // Smaller short-vector ratio => leaky, so AUC(sim_sv > leaky_sv)
    let leaky_auc_keyfree_hnp = roc_auc(&sim_hnp_sv_scores, &leaky_hnp_sv_scores);
    let leaky_mean_hnp_sv_ratio =
        leaky_hnp_sv_scores.iter().sum::<f64>() / (leaky_hnp_sv_scores.len() as f64);
    let sim_mean_hnp_sv_ratio =
        sim_hnp_sv_scores.iter().sum::<f64>() / (sim_hnp_sv_scores.len() as f64);

    // 3B: Bulletproofs Folding Scalar-Homomorphism Invariance (2,800 challenges across 28 curves)
    let fold_per_curve = 100usize;
    let mut folding_total = 0usize;
    let mut folding_exact_verified = 0usize;
    let mut kfold_counts = vec![0usize; bins];
    let mut qfold_x_counts = vec![0usize; bins];
    let mut min_dist_sum = 0.0f64;

    for curve in core_curves {
        let n = curve.n;
        let k = rng_fold.gen_nonzero(n);
        let q = curve.scalar_mul(k, curve.g);
        for _ in 0..fold_per_curve {
            let u = rng_fold.gen_nonzero(n);
            let u_inv = inv_mod(u, n).expect("nonzero challenge inverse");
            let q_fold = curve.add(curve.scalar_mul(u_inv, curve.g), curve.scalar_mul(u, q));
            let k_fold = add_mod(u_inv, mul_mod(u, k, n), n);
            let q_check = curve.scalar_mul(k_fold, curve.g);
            if q_fold == q_check {
                folding_exact_verified += 1;
            }
            folding_total += 1;

            kfold_counts[bin_idx(k_fold, n, bins)] += 1;
            let qx = match q_fold {
                Point::Inf => 0,
                Point::Aff(x, _) => x,
            };
            qfold_x_counts[bin_idx(qx, curve.p, bins)] += 1;
            let dist = k_fold.min(n - k_fold);
            min_dist_sum += (dist as f64) / (n as f64);
        }
    }

    Panel3Report {
        real_total: total_expected,
        real_valid,
        sim_total: total_expected,
        sim_valid,
        hvzk_auc_rx,
        hvzk_auc_c,
        hvzk_auc_s,
        hvzk_auc_combined,
        hvzk_auc_worst_dev,
        hvzk_mi_bc_s_ck,
        hvzk_mi_bc_rx_k,
        hvzk_mi_bc_s_k,
        leaky_total: total_expected,
        leaky_valid,
        leaky_mi_bc_s_ck,
        leaky_auc_residual,
        leaky_auc_keyfree_hnp,
        leaky_mean_hnp_sv_ratio,
        sim_mean_hnp_sv_ratio,
        folding_total,
        folding_exact_verified,
        folding_chi2_df_kfold: chi2_per_df_uniform(&kfold_counts),
        folding_chi2_df_qfold_x: chi2_per_df_uniform(&qfold_x_counts),
        folding_mean_min_dist: min_dist_sum / (folding_total as f64),
    }
}
