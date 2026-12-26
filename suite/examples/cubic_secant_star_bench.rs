//! Frozen Benchmark Runner for `CubicSecantStarIC` (2.0x Weight-<=2 Compression,
//! 0.5 sqrts/pt) with Sparse Wiedemann + Adaptive Oversampling at c = 1.2
//! across `b = 14..26`.
//!
//! Compares:
//! - Arm 1: `CubicSecantStarIC` (`U = (M+1)/2`, ~2.0x compression, weight <= 2)
//! - Arm 2: `CubicFiberIC` (`U = 2/3 M`, 1.5x compression, adaptive oversample)
//! - Arm 3: Matched-M `StandardCube3IC` (`U = M`, adaptive oversample)
//! - Arm 4: Matched-U `StandardCube3IC` (`M_std = U_star`, adaptive oversample)

use cryptanalysis_suite::cryptanalysis::cubic_fiber_cuberoot_ic::{
    cube_root_target_m, eval_point_split, generate_ordinary_prime_curve, AffinePt, FactorBaseMode,
    OpLedger, SplitMix64,
};
use cryptanalysis_suite::cryptanalysis::cubic_fiber_wiedemann::prepare_cube_ic_wiedemann;
use cryptanalysis_suite::cryptanalysis::cubic_secant_star_ic::{
    adaptive_oversample, prepare_secant_star_wiedemann,
};
use serde::{Deserialize, Serialize};
use std::fs;
use std::path::PathBuf;

#[derive(Deserialize)]
struct SeedsManifest {
    exhaustive_control: ControlSeed,
    star_ladder: StarLadderSeed,
}

#[derive(Deserialize)]
struct ControlSeed {
    bits: u32,
    curve_seed: u64,
}

#[derive(Deserialize)]
struct StarLadderSeed {
    bit_rungs: Vec<u32>,
    curves_per_rung: usize,
    targets_per_curve: usize,
    factor_base_c_multiplier: f64,
    curve_stream_salt: u64,
    target_stream_salt: u64,
    probe_stream_salt: u64,
    wiedemann_seed_salt: u64,
}

#[derive(Serialize)]
struct ArmMetrics {
    m_points: usize,
    u_unknowns: usize,
    peak_table_entries: usize,
    wiedemann_rounds: usize,
    mean_row_weight: f64,
    fb_build_muls: u64,
    pair_table_muls: u64,
    rel_collect_muls: u64,
    la_muls: u64,
    la_cert_muls: u64,
    offline_work_muls: u64,
    mean_online_descent_muls: f64,
    cold_work_muls: f64,
}

#[derive(Serialize)]
struct RatioStats {
    gmean: f64,
    min: f64,
    max: f64,
    wins_below_1: usize,
    wins_below_060: usize,
    wins_below_045: usize,
    total: usize,
}

#[derive(Serialize)]
struct RungSummary {
    bits: u32,
    mean_order: f64,
    mean_m_star: f64,
    mean_u_star: f64,
    mean_u_fiber: f64,
    mean_rounds_star: f64,
    mean_rounds_fiber: f64,
    mean_rounds_std_m: f64,
    mean_row_wt_star: f64,
    mean_row_wt_std_m: f64,
    gmean_star_fb: f64,
    gmean_std_m_fb: f64,
    gmean_star_la: f64,
    gmean_fiber_la: f64,
    gmean_std_m_la: f64,
    gmean_star_cold: f64,
    gmean_fiber_cold: f64,
    gmean_std_m_cold: f64,
    gmean_std_u_cold: f64,
    gmean_star_desc: f64,
    star_vs_std_m_fb: RatioStats,
    star_vs_std_m_la: RatioStats,
    star_vs_std_m_cold: RatioStats,
    star_vs_fiber_cold: RatioStats,
    star_vs_std_u_cold: RatioStats,
}

#[derive(Serialize)]
struct ScalingFit {
    name: String,
    slope: f64,
    intercept: f64,
    r2: f64,
}

#[derive(Serialize)]
struct ControlSummary {
    bits: u32,
    p: u64,
    order: u64,
    m_points: usize,
    u_unknowns: usize,
    scalars_passed: u64,
    scalars_tested: u64,
}

#[derive(Serialize)]
struct FullSummary {
    exhaustive_control: ControlSummary,
    rung_summaries: Vec<RungSummary>,
    scaling_fits: Vec<ScalingFit>,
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
        wins_below_060: vals.iter().filter(|&&v| v < 0.60).count(),
        wins_below_045: vals.iter().filter(|&&v| v < 0.45).count(),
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

fn measure_prepared(
    prep: &cryptanalysis_suite::cryptanalysis::cubic_fiber_cuberoot_ic::PreparedCubeIc,
    diag: &cryptanalysis_suite::cryptanalysis::cubic_fiber_wiedemann::WiedemannDiagnostics,
    probe_seed: u64,
    targets: &[(u64, u64, u64)],
) -> ArmMetrics {
    let rep = &prep.offline_report;
    let mut desc_sum = 0u64;
    let mut ver_sum = 0u64;
    for (idx, &(secret_d, qx, qy)) in targets.iter().enumerate() {
        let out = eval_point_split(prep, qx, qy, probe_seed.wrapping_add(100_000 + idx as u64))
            .unwrap_or_else(|| panic!("eval_point failed on target {idx}"));
        assert_eq!(out.scalar, secret_d);
        desc_sum += out.descent_ops.mul_total();
        ver_sum += out.verify_ops.mul_total();
    }
    let nt = targets.len() as f64;
    let fb_build_muls = rep.fb_build.mul_total();
    let pair_table_muls = rep.pair_table.mul_total();
    let rel_collect_muls = rep.rel_collect.mul_total();
    let la_muls = rep.linear_algebra.la_muls;
    let la_cert_muls = rep.linear_algebra.mul_total();
    let offline_work_muls =
        fb_build_muls + pair_table_muls + rel_collect_muls + la_muls + la_cert_muls;
    let mean_online_descent_muls = desc_sum as f64 / nt;
    let cold_work_muls = offline_work_muls as f64 + (desc_sum + ver_sum) as f64 / nt;

    ArmMetrics {
        m_points: rep.m_points,
        u_unknowns: rep.u_unknowns,
        peak_table_entries: rep.peak_table_entries,
        wiedemann_rounds: diag.rounds,
        mean_row_weight: diag.final_nnz as f64 / diag.final_rows.max(1) as f64,
        fb_build_muls,
        pair_table_muls,
        rel_collect_muls,
        la_muls,
        la_cert_muls,
        offline_work_muls,
        mean_online_descent_muls,
        cold_work_muls,
    }
}

fn main() {
    let raw = fs::read_to_string("research/cuberoot_secant_star_20261225/SEEDS.json")
        .expect("read SEEDS.json");
    let seeds: SeedsManifest = serde_json::from_str(&raw).expect("parse SEEDS.json");

    // 1. Exhaustive 11-bit control curve
    let ctrl = generate_ordinary_prime_curve(
        seeds.exhaustive_control.bits,
        seeds.exhaustive_control.curve_seed,
    );
    let ctrl_m = cube_root_target_m(ctrl.p, 1.5, 2) | 1;
    let (ctrl_prep, _ctrl_diag) =
        prepare_secant_star_wiedemann(&ctrl, ctrl_m, 111, 222, 333).expect("ctrl star");
    let mut tmp = OpLedger::default();
    let mut cur = ctrl.g;
    let mut passed = 0u64;
    for d in 1..ctrl.order {
        let AffinePt::Pt(qx, qy) = cur else {
            unreachable!()
        };
        let out = eval_point_split(&ctrl_prep, qx, qy, 900_000 + d).expect("ctrl eval");
        assert_eq!(out.scalar, d);
        passed += 1;
        cur = ctrl.add(cur, ctrl.g, &mut tmp);
    }
    let exhaustive_control = ControlSummary {
        bits: seeds.exhaustive_control.bits,
        p: ctrl.p,
        order: ctrl.order,
        m_points: ctrl_prep.offline_report.m_points,
        u_unknowns: ctrl_prep.offline_report.u_unknowns,
        scalars_passed: passed,
        scalars_tested: ctrl.order - 1,
    };
    eprintln!(
        "[CONTROL] b={} p={} r={} M={} U={} passed={}/{}",
        exhaustive_control.bits,
        exhaustive_control.p,
        exhaustive_control.order,
        exhaustive_control.m_points,
        exhaustive_control.u_unknowns,
        exhaustive_control.scalars_passed,
        exhaustive_control.scalars_tested,
    );

    // 2. Scaling ladder across b = 14..26 at cold-optimal c = 1.2
    let sl = &seeds.star_ladder;
    let mut rung_summaries = Vec::new();
    for &bits in &sl.bit_rungs {
        let mut orders = Vec::new();
        let mut m_stars = Vec::new();
        let mut u_stars = Vec::new();
        let mut u_fibers = Vec::new();
        let mut rds_s = Vec::new();
        let mut rds_f = Vec::new();
        let mut rds_sm = Vec::new();
        let mut wt_s = Vec::new();
        let mut wt_sm = Vec::new();
        let mut s_fb = Vec::new();
        let mut sm_fb = Vec::new();
        let mut s_la = Vec::new();
        let mut f_la = Vec::new();
        let mut sm_la = Vec::new();
        let mut s_cold = Vec::new();
        let mut f_cold = Vec::new();
        let mut sm_cold = Vec::new();
        let mut su_cold = Vec::new();
        let mut s_desc = Vec::new();
        let mut r_fb = Vec::new();
        let mut r_la = Vec::new();
        let mut r_cold = Vec::new();
        let mut r_sf = Vec::new();
        let mut r_su = Vec::new();

        for c_idx in 0..sl.curves_per_rung {
            let c_seed = sl
                .curve_stream_salt
                .wrapping_add((bits as u64) * 1000 + c_idx as u64);
            let curve = generate_ordinary_prime_curve(bits, c_seed);

            let mut t_rng = SplitMix64::new(
                sl.target_stream_salt
                    .wrapping_add((bits as u64) * 1000 + c_idx as u64),
            );
            let mut targets = Vec::with_capacity(sl.targets_per_curve);
            let mut tmp_ops = OpLedger::default();
            for _ in 0..sl.targets_per_curve {
                let d = 1 + t_rng.next_range(curve.order - 1);
                let AffinePt::Pt(qx, qy) = curve.scalar_mul(d, curve.g, &mut tmp_ops) else {
                    unreachable!()
                };
                targets.push((d, qx, qy));
            }

            // Pick odd M aligned for exact 2.0x star (M = 1 + 2K), and match M across Star, Fiber, StdM.
            let m_raw = cube_root_target_m(curve.p, sl.factor_base_c_multiplier, 3);
            let m_star = if m_raw % 2 == 0 { m_raw + 1 } else { m_raw };
            let fb_seed = c_seed.wrapping_mul(31) ^ 0x55aa_1234;
            let probe_seed = sl
                .probe_stream_salt
                .wrapping_add((bits as u64) * 1000 + c_idx as u64);
            let w_seed = sl
                .wiedemann_seed_salt
                .wrapping_add((bits as u64) * 1000 + c_idx as u64);

            let (prep_s, diag_s) =
                prepare_secant_star_wiedemann(&curve, m_star, fb_seed, probe_seed, w_seed)
                    .expect("star");
            let arm_s = measure_prepared(&prep_s, &diag_s, probe_seed, &targets);

            let u_f_est = (m_star / 3) * 2 + (m_star % 3);
            let (prep_f, diag_f) = prepare_cube_ic_wiedemann(
                &curve,
                FactorBaseMode::CubicFiber,
                m_star,
                adaptive_oversample(u_f_est),
                fb_seed,
                probe_seed,
                w_seed,
            )
            .expect("fiber");
            let arm_f = measure_prepared(&prep_f, &diag_f, probe_seed, &targets);

            let (prep_sm, diag_sm) = prepare_cube_ic_wiedemann(
                &curve,
                FactorBaseMode::Standard,
                m_star,
                adaptive_oversample(m_star),
                fb_seed,
                probe_seed,
                w_seed,
            )
            .expect("stdM");
            let arm_sm = measure_prepared(&prep_sm, &diag_sm, probe_seed, &targets);

            let (prep_su, diag_su) = prepare_cube_ic_wiedemann(
                &curve,
                FactorBaseMode::Standard,
                arm_s.u_unknowns,
                adaptive_oversample(arm_s.u_unknowns),
                fb_seed,
                probe_seed,
                w_seed,
            )
            .expect("stdU");
            let arm_su = measure_prepared(&prep_su, &diag_su, probe_seed, &targets);

            orders.push(curve.order as f64);
            m_stars.push(arm_s.m_points as f64);
            u_stars.push(arm_s.u_unknowns as f64);
            u_fibers.push(arm_f.u_unknowns as f64);
            rds_s.push(arm_s.wiedemann_rounds as f64);
            rds_f.push(arm_f.wiedemann_rounds as f64);
            rds_sm.push(arm_sm.wiedemann_rounds as f64);
            wt_s.push(arm_s.mean_row_weight);
            wt_sm.push(arm_sm.mean_row_weight);
            s_fb.push(arm_s.fb_build_muls as f64);
            sm_fb.push(arm_sm.fb_build_muls as f64);
            s_la.push(arm_s.la_muls as f64);
            f_la.push(arm_f.la_muls as f64);
            sm_la.push(arm_sm.la_muls as f64);
            s_cold.push(arm_s.cold_work_muls);
            f_cold.push(arm_f.cold_work_muls);
            sm_cold.push(arm_sm.cold_work_muls);
            su_cold.push(arm_su.cold_work_muls);
            s_desc.push(arm_s.mean_online_descent_muls);

            r_fb.push(arm_s.fb_build_muls as f64 / arm_sm.fb_build_muls.max(1) as f64);
            r_la.push(arm_s.la_muls as f64 / arm_sm.la_muls.max(1) as f64);
            r_cold.push(arm_s.cold_work_muls / arm_sm.cold_work_muls);
            r_sf.push(arm_s.cold_work_muls / arm_f.cold_work_muls);
            r_su.push(arm_s.cold_work_muls / arm_su.cold_work_muls);
        }

        let nc = orders.len() as f64;
        let rs = RungSummary {
            bits,
            mean_order: orders.iter().sum::<f64>() / nc,
            mean_m_star: m_stars.iter().sum::<f64>() / nc,
            mean_u_star: u_stars.iter().sum::<f64>() / nc,
            mean_u_fiber: u_fibers.iter().sum::<f64>() / nc,
            mean_rounds_star: rds_s.iter().sum::<f64>() / nc,
            mean_rounds_fiber: rds_f.iter().sum::<f64>() / nc,
            mean_rounds_std_m: rds_sm.iter().sum::<f64>() / nc,
            mean_row_wt_star: wt_s.iter().sum::<f64>() / nc,
            mean_row_wt_std_m: wt_sm.iter().sum::<f64>() / nc,
            gmean_star_fb: gmean(&s_fb),
            gmean_std_m_fb: gmean(&sm_fb),
            gmean_star_la: gmean(&s_la),
            gmean_fiber_la: gmean(&f_la),
            gmean_std_m_la: gmean(&sm_la),
            gmean_star_cold: gmean(&s_cold),
            gmean_fiber_cold: gmean(&f_cold),
            gmean_std_m_cold: gmean(&sm_cold),
            gmean_std_u_cold: gmean(&su_cold),
            gmean_star_desc: gmean(&s_desc),
            star_vs_std_m_fb: ratio_stats(&r_fb),
            star_vs_std_m_la: ratio_stats(&r_la),
            star_vs_std_m_cold: ratio_stats(&r_cold),
            star_vs_fiber_cold: ratio_stats(&r_sf),
            star_vs_std_u_cold: ratio_stats(&r_su),
        };
        eprintln!(
            "[STAR b={:2}] M={:5.1} U={:5.1} rds={:.2}/{:.2}/{:.2} wt={:.2}/{:.2} | S/StdM FB={:.3} LA={:.3}[{:.3},{:.3}](<0.45:{}/4) Cold={:.3}[{:.3},{:.3}](<0.60:{}/4) | S/Fiber={:.3} | S/StdU={:.3}({}/4)",
            rs.bits,
            rs.mean_m_star,
            rs.mean_u_star,
            rs.mean_rounds_star,
            rs.mean_rounds_fiber,
            rs.mean_rounds_std_m,
            rs.mean_row_wt_star,
            rs.mean_row_wt_std_m,
            rs.star_vs_std_m_fb.gmean,
            rs.star_vs_std_m_la.gmean,
            rs.star_vs_std_m_la.min,
            rs.star_vs_std_m_la.max,
            rs.star_vs_std_m_la.wins_below_045,
            rs.star_vs_std_m_cold.gmean,
            rs.star_vs_std_m_cold.min,
            rs.star_vs_std_m_cold.max,
            rs.star_vs_std_m_cold.wins_below_060,
            rs.star_vs_fiber_cold.gmean,
            rs.star_vs_std_u_cold.gmean,
            rs.star_vs_std_u_cold.wins_below_1,
        );
        rung_summaries.push(rs);
    }

    let orders: Vec<f64> = rung_summaries.iter().map(|r| r.mean_order).collect();
    let scaling_fits = vec![
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_star_la).collect::<Vec<_>>(),
            "SecantStar_LA_muls",
        ),
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_star_cold).collect::<Vec<_>>(),
            "SecantStar_Cold_muls",
        ),
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_std_m_cold).collect::<Vec<_>>(),
            "StandardM_Cold_muls",
        ),
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_star_desc).collect::<Vec<_>>(),
            "SecantStar_Online_Descent_muls",
        ),
    ];
    for fit in &scaling_fits {
        eprintln!(
            "[FIT] {:32} exponent={:.4}  R2={:.4}",
            fit.name, fit.slope, fit.r2
        );
    }

    let summary = FullSummary {
        exhaustive_control,
        rung_summaries,
        scaling_fits,
    };
    let out_path = PathBuf::from("research/cuberoot_secant_star_20261225/results-summary.json");
    let json = serde_json::to_string(&summary).expect("serialize summary");
    fs::write(&out_path, format!("{json}\n")).expect("write results-summary.json");
    eprintln!("Wrote {}", out_path.display());
}
