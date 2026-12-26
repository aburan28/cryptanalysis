//! Frozen Benchmark Runner for Sparse Wiedemann `O(U^2) = O(p^(2/3))` LA,
//! Matched-U Baseline, and Adaptive-c Pareto Sweep on `CubicFiberIC`.
//!
//! Reads `research/cuberoot_wiedemann_la_20261221/SEEDS.json` and writes
//! compact results to `research/cuberoot_wiedemann_la_20261221/results-summary.json`.
//!
//! Records exact Wiedemann round/attempt counts, `nnz / R` row weights, zero
//! inversion double-counting (`la_muls` only), and exact per-curve threshold
//! win counts (`< 0.65`, `< 0.75`, `< 1.0`).

use cryptanalysis_suite::cryptanalysis::cubic_fiber_cuberoot_ic::{
    cube_root_target_m, eval_point_split, generate_ordinary_prime_curve, AffinePt, FactorBaseMode,
    OpLedger, SplitMix64,
};
use cryptanalysis_suite::cryptanalysis::cubic_fiber_wiedemann::prepare_cube_ic_wiedemann;
use serde::{Deserialize, Serialize};
use std::fs;
use std::path::PathBuf;

#[derive(Deserialize)]
struct SeedsManifest {
    wiedemann_ladder: WiedemannLadderSeed,
    adaptive_c_sweep: AdaptiveCSweepSeed,
}

#[derive(Deserialize)]
struct WiedemannLadderSeed {
    bit_rungs: Vec<u32>,
    curves_per_rung: usize,
    targets_per_curve: usize,
    factor_base_c_multiplier: f64,
    oversample_rows: usize,
    curve_stream_salt: u64,
    target_stream_salt: u64,
    probe_stream_salt: u64,
    wiedemann_seed_salt: u64,
}

#[derive(Deserialize)]
struct AdaptiveCSweepSeed {
    bit_rungs: Vec<u32>,
    curves_per_rung: usize,
    targets_per_curve: usize,
    c_values: Vec<f64>,
}

#[derive(Serialize)]
struct ArmMetrics {
    m_points: usize,
    u_unknowns: usize,
    peak_table_entries: usize,
    probes_tried: u64,
    wiedemann_rounds: usize,
    wiedemann_attempts: usize,
    final_rows: usize,
    final_nnz: usize,
    mean_row_weight: f64,
    fb_build_muls: u64,
    pair_table_muls: u64,
    rel_collect_muls: u64,
    la_muls: u64,
    la_cert_muls: u64,
    offline_work_muls: u64,
    mean_online_descent_muls: f64,
    mean_online_verify_muls: f64,
    cold_work_muls: f64,
}

#[derive(Serialize)]
struct RatioStats {
    gmean: f64,
    min: f64,
    max: f64,
    wins_below_1: usize,
    wins_below_075: usize,
    wins_below_065: usize,
    total: usize,
}

#[derive(Serialize)]
struct RungSummary {
    bits: u32,
    mean_order: f64,
    mean_m_fiber: f64,
    mean_u_fiber: f64,
    mean_u_tree: f64,
    mean_rounds_fiber: f64,
    mean_rounds_tree: f64,
    mean_rounds_std_m: f64,
    mean_row_wt_fiber: f64,
    mean_row_wt_tree: f64,
    mean_row_wt_std_m: f64,
    gmean_fiber_la: f64,
    gmean_tree_la: f64,
    gmean_std_m_la: f64,
    gmean_fiber_cold: f64,
    gmean_tree_cold: f64,
    gmean_std_m_cold: f64,
    gmean_std_u_cold: f64,
    gmean_std_u_rel: f64,
    gmean_fiber_rel: f64,
    fiber_vs_std_m_la: RatioStats,
    tree_vs_std_m_la: RatioStats,
    fiber_vs_std_m_cold: RatioStats,
    tree_vs_std_m_cold: RatioStats,
    fiber_vs_std_u_cold: RatioStats,
    fiber_vs_std_u_rel: RatioStats,
}

#[derive(Serialize)]
struct AdaptiveCRow {
    bits: u32,
    c: f64,
    mean_m: f64,
    mean_u: f64,
    mean_rounds: f64,
    mean_peak_table: f64,
    gmean_cold_muls: f64,
    gmean_rel_muls: f64,
    gmean_la_muls: f64,
    gmean_online_descent_muls: f64,
}

#[derive(Serialize)]
struct ScalingFit {
    name: String,
    slope: f64,
    intercept: f64,
    r2: f64,
}

#[derive(Serialize)]
struct FullSummary {
    rung_summaries: Vec<RungSummary>,
    scaling_fits: Vec<ScalingFit>,
    adaptive_c_rows: Vec<AdaptiveCRow>,
}

fn gmean(vals: &[f64]) -> f64 {
    let s: f64 = vals.iter().map(|&v| v.max(1e-12).ln()).sum();
    (s / vals.len().max(1) as f64).exp()
}

fn ratio_stats(vals: &[f64]) -> RatioStats {
    let min = vals.iter().copied().fold(f64::INFINITY, f64::min);
    let max = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    RatioStats {
        gmean: gmean(vals),
        min,
        max,
        wins_below_1: vals.iter().filter(|&&v| v < 1.0).count(),
        wins_below_075: vals.iter().filter(|&&v| v < 0.75).count(),
        wins_below_065: vals.iter().filter(|&&v| v < 0.65).count(),
        total: vals.len(),
    }
}

fn ols_log2_fit(xs: &[f64], ys: &[f64], name: &str) -> ScalingFit {
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|&x| x.log2()).collect();
    let ly: Vec<f64> = ys.iter().map(|&y| y.max(1e-12).log2()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    let mut sst = 0.0;
    for i in 0..lx.len() {
        num += (lx[i] - mx) * (ly[i] - my);
        den += (lx[i] - mx) * (lx[i] - mx);
        sst += (ly[i] - my) * (ly[i] - my);
    }
    let slope = if den > 0.0 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    let mut ssr = 0.0;
    for i in 0..lx.len() {
        let pred = intercept + slope * lx[i];
        ssr += (ly[i] - pred) * (ly[i] - pred);
    }
    let r2 = if sst > 0.0 { 1.0 - ssr / sst } else { 1.0 };
    ScalingFit {
        name: name.to_string(),
        slope,
        intercept,
        r2,
    }
}

fn run_arm(
    curve: &cryptanalysis_suite::cryptanalysis::cubic_fiber_cuberoot_ic::OrdCurve,
    mode: FactorBaseMode,
    target_m: usize,
    oversample: usize,
    fb_seed: u64,
    probe_seed: u64,
    w_seed: u64,
    targets: &[(u64, u64, u64)],
) -> ArmMetrics {
    let (prep, diag) = prepare_cube_ic_wiedemann(
        curve, mode, target_m, oversample, fb_seed, probe_seed, w_seed,
    )
    .unwrap_or_else(|e| panic!("prepare_cube_ic_wiedemann({mode:?}, M={target_m}) failed: {e}"));
    let rep = &prep.offline_report;

    let mut desc_sum = 0u64;
    let mut ver_sum = 0u64;
    for (idx, &(secret_d, qx, qy)) in targets.iter().enumerate() {
        let out = eval_point_split(&prep, qx, qy, probe_seed.wrapping_add(100_000 + idx as u64))
            .unwrap_or_else(|| panic!("eval_point failed for {mode:?} target {idx}"));
        assert_eq!(out.scalar, secret_d);
        desc_sum += out.descent_ops.mul_total();
        ver_sum += out.verify_ops.mul_total();
    }
    let nt = targets.len() as f64;
    let fb_build_muls = rep.fb_build.mul_total();
    let pair_table_muls = rep.pair_table.mul_total();
    let rel_collect_muls = rep.rel_collect.mul_total();
    // Exact zero-double-counting LA muls (inv_r already charges its pow_r muls into la_muls).
    let la_muls = rep.linear_algebra.la_muls;
    let la_cert_muls = rep.linear_algebra.mul_total();
    let offline_work_muls =
        fb_build_muls + pair_table_muls + rel_collect_muls + la_muls + la_cert_muls;
    let mean_online_descent_muls = desc_sum as f64 / nt;
    let mean_online_verify_muls = ver_sum as f64 / nt;
    let cold_work_muls =
        offline_work_muls as f64 + mean_online_descent_muls + mean_online_verify_muls;

    ArmMetrics {
        m_points: rep.m_points,
        u_unknowns: rep.u_unknowns,
        peak_table_entries: rep.peak_table_entries,
        probes_tried: rep.probes_tried,
        wiedemann_rounds: diag.rounds,
        wiedemann_attempts: diag.total_attempts,
        final_rows: diag.final_rows,
        final_nnz: diag.final_nnz,
        mean_row_weight: diag.final_nnz as f64 / diag.final_rows.max(1) as f64,
        fb_build_muls,
        pair_table_muls,
        rel_collect_muls,
        la_muls,
        la_cert_muls,
        offline_work_muls,
        mean_online_descent_muls,
        mean_online_verify_muls,
        cold_work_muls,
    }
}

fn main() {
    let raw = fs::read_to_string("research/cuberoot_wiedemann_la_20261221/SEEDS.json")
        .expect("read SEEDS.json");
    let seeds: SeedsManifest = serde_json::from_str(&raw).expect("parse SEEDS.json");
    let wl = &seeds.wiedemann_ladder;

    let mut rung_summaries = Vec::new();
    for &bits in &wl.bit_rungs {
        let mut orders = Vec::new();
        let mut m_f = Vec::new();
        let mut u_f = Vec::new();
        let mut u_t = Vec::new();
        let mut rds_f = Vec::new();
        let mut rds_t = Vec::new();
        let mut rds_sm = Vec::new();
        let mut wt_f = Vec::new();
        let mut wt_t = Vec::new();
        let mut wt_sm = Vec::new();
        let mut f_la = Vec::new();
        let mut t_la = Vec::new();
        let mut sm_la = Vec::new();
        let mut f_cold = Vec::new();
        let mut t_cold = Vec::new();
        let mut sm_cold = Vec::new();
        let mut su_cold = Vec::new();
        let mut f_rel = Vec::new();
        let mut su_rel = Vec::new();
        let mut r_f_sm_la = Vec::new();
        let mut r_t_sm_la = Vec::new();
        let mut r_f_sm_cold = Vec::new();
        let mut r_t_sm_cold = Vec::new();
        let mut r_f_su_cold = Vec::new();
        let mut r_f_su_rel = Vec::new();

        for c_idx in 0..wl.curves_per_rung {
            let c_seed = wl
                .curve_stream_salt
                .wrapping_add((bits as u64) * 1000 + c_idx as u64);
            let curve = generate_ordinary_prime_curve(bits, c_seed);

            let mut t_rng = SplitMix64::new(
                wl.target_stream_salt
                    .wrapping_add((bits as u64) * 1000 + c_idx as u64),
            );
            let mut targets = Vec::with_capacity(wl.targets_per_curve);
            let mut tmp_ops = OpLedger::default();
            for _ in 0..wl.targets_per_curve {
                let d = 1 + t_rng.next_range(curve.order - 1);
                let AffinePt::Pt(qx, qy) = curve.scalar_mul(d, curve.g, &mut tmp_ops) else {
                    unreachable!()
                };
                targets.push((d, qx, qy));
            }

            let m_fiber = cube_root_target_m(curve.p, wl.factor_base_c_multiplier, 3);
            let m_tree = cube_root_target_m(curve.p, wl.factor_base_c_multiplier, 7);
            let fb_seed = c_seed.wrapping_mul(31) ^ 0x55aa_1234;
            let probe_seed = wl
                .probe_stream_salt
                .wrapping_add((bits as u64) * 1000 + c_idx as u64);
            let w_seed = wl
                .wiedemann_seed_salt
                .wrapping_add((bits as u64) * 1000 + c_idx as u64);

            let arm_f = run_arm(
                &curve,
                FactorBaseMode::CubicFiber,
                m_fiber,
                wl.oversample_rows,
                fb_seed,
                probe_seed,
                w_seed,
                &targets,
            );
            let arm_t = run_arm(
                &curve,
                FactorBaseMode::CubicSecantTree,
                m_tree,
                wl.oversample_rows,
                fb_seed,
                probe_seed,
                w_seed,
                &targets,
            );
            let arm_sm = run_arm(
                &curve,
                FactorBaseMode::Standard,
                m_fiber,
                wl.oversample_rows,
                fb_seed,
                probe_seed,
                w_seed,
                &targets,
            );
            let arm_su = run_arm(
                &curve,
                FactorBaseMode::Standard,
                arm_f.u_unknowns,
                wl.oversample_rows,
                fb_seed,
                probe_seed,
                w_seed,
                &targets,
            );

            orders.push(curve.order as f64);
            m_f.push(arm_f.m_points as f64);
            u_f.push(arm_f.u_unknowns as f64);
            u_t.push(arm_t.u_unknowns as f64);
            rds_f.push(arm_f.wiedemann_rounds as f64);
            rds_t.push(arm_t.wiedemann_rounds as f64);
            rds_sm.push(arm_sm.wiedemann_rounds as f64);
            wt_f.push(arm_f.mean_row_weight);
            wt_t.push(arm_t.mean_row_weight);
            wt_sm.push(arm_sm.mean_row_weight);
            f_la.push(arm_f.la_muls as f64);
            t_la.push(arm_t.la_muls as f64);
            sm_la.push(arm_sm.la_muls as f64);
            f_cold.push(arm_f.cold_work_muls);
            t_cold.push(arm_t.cold_work_muls);
            sm_cold.push(arm_sm.cold_work_muls);
            su_cold.push(arm_su.cold_work_muls);
            f_rel.push(arm_f.rel_collect_muls as f64);
            su_rel.push(arm_su.rel_collect_muls as f64);

            r_f_sm_la.push(arm_f.la_muls as f64 / arm_sm.la_muls.max(1) as f64);
            r_t_sm_la.push(arm_t.la_muls as f64 / arm_sm.la_muls.max(1) as f64);
            r_f_sm_cold.push(arm_f.cold_work_muls / arm_sm.cold_work_muls);
            r_t_sm_cold.push(arm_t.cold_work_muls / arm_sm.cold_work_muls);
            r_f_su_cold.push(arm_f.cold_work_muls / arm_su.cold_work_muls);
            r_f_su_rel.push(arm_f.rel_collect_muls as f64 / arm_su.rel_collect_muls.max(1) as f64);
        }

        let nc = orders.len() as f64;
        let rs = RungSummary {
            bits,
            mean_order: orders.iter().sum::<f64>() / nc,
            mean_m_fiber: m_f.iter().sum::<f64>() / nc,
            mean_u_fiber: u_f.iter().sum::<f64>() / nc,
            mean_u_tree: u_t.iter().sum::<f64>() / nc,
            mean_rounds_fiber: rds_f.iter().sum::<f64>() / nc,
            mean_rounds_tree: rds_t.iter().sum::<f64>() / nc,
            mean_rounds_std_m: rds_sm.iter().sum::<f64>() / nc,
            mean_row_wt_fiber: wt_f.iter().sum::<f64>() / nc,
            mean_row_wt_tree: wt_t.iter().sum::<f64>() / nc,
            mean_row_wt_std_m: wt_sm.iter().sum::<f64>() / nc,
            gmean_fiber_la: gmean(&f_la),
            gmean_tree_la: gmean(&t_la),
            gmean_std_m_la: gmean(&sm_la),
            gmean_fiber_cold: gmean(&f_cold),
            gmean_tree_cold: gmean(&t_cold),
            gmean_std_m_cold: gmean(&sm_cold),
            gmean_std_u_cold: gmean(&su_cold),
            gmean_std_u_rel: gmean(&su_rel),
            gmean_fiber_rel: gmean(&f_rel),
            fiber_vs_std_m_la: ratio_stats(&r_f_sm_la),
            tree_vs_std_m_la: ratio_stats(&r_t_sm_la),
            fiber_vs_std_m_cold: ratio_stats(&r_f_sm_cold),
            tree_vs_std_m_cold: ratio_stats(&r_t_sm_cold),
            fiber_vs_std_u_cold: ratio_stats(&r_f_su_cold),
            fiber_vs_std_u_rel: ratio_stats(&r_f_su_rel),
        };
        eprintln!(
            "[WIEDEMANN b={:2}] M={:.2} U={:.1}/{:.1} rds={:.2}/{:.2}/{:.2} wt={:.2}/{:.2}/{:.2} | F/StdM LA={:.3}[{:.3},{:.3}](<0.75:{}/4) Cold={:.3} | T/StdM LA={:.3}[{:.3},{:.3}](<0.65:{}/4) Cold={:.3} | F/StdU Cold={:.3} Rel={:.3}",
            rs.bits,
            rs.mean_m_fiber,
            rs.mean_u_fiber,
            rs.mean_u_tree,
            rs.mean_rounds_fiber,
            rs.mean_rounds_tree,
            rs.mean_rounds_std_m,
            rs.mean_row_wt_fiber,
            rs.mean_row_wt_tree,
            rs.mean_row_wt_std_m,
            rs.fiber_vs_std_m_la.gmean,
            rs.fiber_vs_std_m_la.min,
            rs.fiber_vs_std_m_la.max,
            rs.fiber_vs_std_m_la.wins_below_075,
            rs.fiber_vs_std_m_cold.gmean,
            rs.tree_vs_std_m_la.gmean,
            rs.tree_vs_std_m_la.min,
            rs.tree_vs_std_m_la.max,
            rs.tree_vs_std_m_la.wins_below_065,
            rs.tree_vs_std_m_cold.gmean,
            rs.fiber_vs_std_u_cold.gmean,
            rs.fiber_vs_std_u_rel.gmean,
        );
        rung_summaries.push(rs);
    }

    let orders: Vec<f64> = rung_summaries.iter().map(|r| r.mean_order).collect();
    let scaling_fits = vec![
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_fiber_la).collect::<Vec<_>>(),
            "Wiedemann_CubicFiber_LA_muls",
        ),
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_tree_la).collect::<Vec<_>>(),
            "Wiedemann_SecantTree_LA_muls",
        ),
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_std_m_la).collect::<Vec<_>>(),
            "Wiedemann_StandardM_LA_muls",
        ),
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_fiber_cold).collect::<Vec<_>>(),
            "Wiedemann_CubicFiber_Cold_muls",
        ),
    ];
    for fit in &scaling_fits {
        eprintln!(
            "[FIT] {:34} exponent={:.4}  R2={:.4}",
            fit.name, fit.slope, fit.r2
        );
    }

    let ac = &seeds.adaptive_c_sweep;
    let mut adaptive_c_rows = Vec::new();
    for &bits in &ac.bit_rungs {
        for &c_val in &ac.c_values {
            let mut ms = Vec::new();
            let mut us = Vec::new();
            let mut rds = Vec::new();
            let mut peaks = Vec::new();
            let mut colds = Vec::new();
            let mut rels = Vec::new();
            let mut las = Vec::new();
            let mut descs = Vec::new();
            for c_idx in 0..ac.curves_per_rung {
                let c_seed = wl
                    .curve_stream_salt
                    .wrapping_add((bits as u64) * 1000 + c_idx as u64);
                let curve = generate_ordinary_prime_curve(bits, c_seed);
                let mut t_rng = SplitMix64::new(
                    wl.target_stream_salt
                        .wrapping_add((bits as u64) * 1000 + c_idx as u64),
                );
                let mut targets = Vec::with_capacity(ac.targets_per_curve);
                let mut tmp_ops = OpLedger::default();
                for _ in 0..ac.targets_per_curve {
                    let d = 1 + t_rng.next_range(curve.order - 1);
                    let AffinePt::Pt(qx, qy) = curve.scalar_mul(d, curve.g, &mut tmp_ops) else {
                        unreachable!()
                    };
                    targets.push((d, qx, qy));
                }
                let m = cube_root_target_m(curve.p, c_val, 3);
                let arm = run_arm(
                    &curve,
                    FactorBaseMode::CubicFiber,
                    m,
                    wl.oversample_rows,
                    c_seed.wrapping_mul(31) ^ 0x55aa_1234,
                    wl.probe_stream_salt
                        .wrapping_add((bits as u64) * 1000 + c_idx as u64),
                    wl.wiedemann_seed_salt
                        .wrapping_add((bits as u64) * 1000 + c_idx as u64),
                    &targets,
                );
                ms.push(arm.m_points as f64);
                us.push(arm.u_unknowns as f64);
                rds.push(arm.wiedemann_rounds as f64);
                peaks.push(arm.peak_table_entries as f64);
                colds.push(arm.cold_work_muls);
                rels.push(arm.rel_collect_muls as f64);
                las.push(arm.la_muls as f64);
                descs.push(arm.mean_online_descent_muls);
            }
            let nc = ms.len() as f64;
            let row = AdaptiveCRow {
                bits,
                c: c_val,
                mean_m: ms.iter().sum::<f64>() / nc,
                mean_u: us.iter().sum::<f64>() / nc,
                mean_rounds: rds.iter().sum::<f64>() / nc,
                mean_peak_table: peaks.iter().sum::<f64>() / nc,
                gmean_cold_muls: gmean(&colds),
                gmean_rel_muls: gmean(&rels),
                gmean_la_muls: gmean(&las),
                gmean_online_descent_muls: gmean(&descs),
            };
            eprintln!(
                "[ADAPT-C b={:2} c={:.1}] M={:5.1} U={:5.1} rds={:.2} peak={:7.0} cold={:9.0} rel={:8.0} la={:8.0} desc={:5.0}",
                row.bits,
                row.c,
                row.mean_m,
                row.mean_u,
                row.mean_rounds,
                row.mean_peak_table,
                row.gmean_cold_muls,
                row.gmean_rel_muls,
                row.gmean_la_muls,
                row.gmean_online_descent_muls,
            );
            adaptive_c_rows.push(row);
        }
    }

    let summary = FullSummary {
        rung_summaries,
        scaling_fits,
        adaptive_c_rows,
    };
    let out_path = PathBuf::from("research/cuberoot_wiedemann_la_20261221/results-summary.json");
    let json = serde_json::to_string(&summary).expect("serialize summary");
    fs::write(&out_path, format!("{json}\n")).expect("write results-summary.json");
    eprintln!("Wrote {}", out_path.display());
}
