//! Frozen Scaling-Ladder & Paired A/B Benchmark Runner for `CubicFiberIC`.
//!
//! Reads `research/cuberoot_cubic_fiber_ecdlp_20261220/SEEDS.json`, executes:
//! 1. Exhaustive coordinate-only control curve (`b = 11`, all `d in 1..r-1`).
//! 2. 6-rung scaling ladder (`b in {12, 14, 16, 18, 20, 22}`, 4 fresh strictly
//!    ordinary prime-order curves per rung, 16 arbitrary coordinate-only
//!    out-of-base targets per curve, paired identically across all 4 arms):
//!    - Arm A: `CubicFiberIC` (Depth-1 Horizontal Cubic Fiber, `U = 2/3 M`)
//!    - Arm B: `CubicSecantTreeIC` (Depth-2 Weight-<=2 Secant-Tree, `U = 4/7 M`)
//!    - Arm C: `StandardCube3IC` (Matched non-fiber 3-summand IC, `U = M`)
//!    - Arm D: `PollardRhoNegFold` (Matched batch-inverted 16-lane negation-folded Pollard rho)
//!
//! Separates `online_descent_muls` from `online_verify_muls`, reports `la_cert_muls`
//! explicitly, fixes even-length medians, and reports per-curve min/max/wins
//! alongside geometric means.

use cryptanalysis_suite::cryptanalysis::cubic_fiber_cuberoot_ic::{
    cube_root_target_m, eval_point_split, generate_ordinary_prime_curve, pollard_rho_neg_fold,
    prepare_cube_ic, AffinePt, FactorBaseMode, OpLedger, SplitMix64,
};
use serde::{Deserialize, Serialize};
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

#[derive(Deserialize)]
struct SeedsManifest {
    exhaustive_control: ExhaustiveControlSeed,
    scaling_ladder: ScalingLadderSeed,
}

#[derive(Deserialize)]
struct ExhaustiveControlSeed {
    bits: u32,
    curve_seed: u64,
}

#[derive(Deserialize)]
struct ScalingLadderSeed {
    bit_rungs: Vec<u32>,
    curves_per_rung: usize,
    targets_per_curve: usize,
    factor_base_c_multiplier: f64,
    curve_stream_salt: u64,
    target_stream_salt: u64,
    probe_stream_salt: u64,
    rho_stream_salt: u64,
}

#[derive(Serialize)]
struct ArmCurveMetrics {
    m_points: usize,
    u_unknowns: usize,
    full_fibers: usize,
    full_trees: usize,
    peak_table_entries: usize,
    probes_tried: u64,
    fb_build_muls: u64,
    pair_table_muls: u64,
    rel_collect_muls: u64,
    la_muls: u64,
    la_cert_muls: u64,
    offline_work_muls: u64,
    mean_online_descent_muls: f64,
    mean_online_verify_muls: f64,
    mean_online_work_muls: f64,
    cold_single_target_work_muls: f64,
    offline_wall_us: u64,
    mean_online_wall_us: f64,
    targets_solved: usize,
}

#[derive(Serialize)]
struct RatioStats {
    gmean: f64,
    min: f64,
    max: f64,
    wins_below_1: usize,
    total: usize,
}

#[derive(Serialize)]
struct CurveBenchRecord {
    bits: u32,
    curve_idx: usize,
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    cubic_fiber: ArmCurveMetrics,
    secant_tree: ArmCurveMetrics,
    standard_ic: ArmCurveMetrics,
    rho_mean_work_muls: f64,
    rho_mean_steps: f64,
    rho_steps_over_sqrt_r: f64,
    rho_mean_wall_us: f64,
    rho_targets_solved: usize,
    ratio_fiber_vs_std_cold: f64,
    ratio_fiber_vs_std_rel: f64,
    ratio_fiber_vs_std_la: f64,
    ratio_tree_vs_std_cold: f64,
    ratio_tree_vs_std_la: f64,
    crossover_n_fiber_vs_rho: Option<f64>,
}

#[derive(Serialize)]
struct RungSummary {
    bits: u32,
    curves: usize,
    targets_total: usize,
    mean_order: f64,
    gmean_fiber_cold: f64,
    gmean_tree_cold: f64,
    gmean_std_cold: f64,
    gmean_fiber_online_descent: f64,
    gmean_fiber_online_verify: f64,
    gmean_fiber_online_total: f64,
    gmean_rho_work: f64,
    mean_rho_steps_over_sqrt_r: f64,
    fiber_vs_std_cold: RatioStats,
    fiber_vs_std_rel: RatioStats,
    fiber_vs_std_la: RatioStats,
    tree_vs_std_cold: RatioStats,
    tree_vs_std_la: RatioStats,
    gmean_gap_fiber_cold_to_rho: f64,
    gmean_speedup_fiber_online_vs_rho: f64,
    median_crossover_n_vs_rho: Option<f64>,
}

#[derive(Serialize)]
struct ExhaustiveControlSummary {
    bits: u32,
    p: u64,
    order: u64,
    m_points: usize,
    u_unknowns: usize,
    scalars_tested: u64,
    scalars_passed: u64,
    mean_online_descent_muls: f64,
    mean_online_verify_muls: f64,
    mean_online_work_muls: f64,
    wall_ms: u64,
}

#[derive(Serialize)]
struct ScalingFit {
    name: String,
    slope: f64,
    intercept: f64,
    r2: f64,
}

#[derive(Serialize)]
struct FullBenchSummary {
    exhaustive_control: ExhaustiveControlSummary,
    rung_summaries: Vec<RungSummary>,
    scaling_fits: Vec<ScalingFit>,
    curve_records: Vec<CurveBenchRecord>,
}

fn gmean(vals: &[f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let s: f64 = vals.iter().map(|&v| v.max(1e-12).ln()).sum();
    (s / vals.len() as f64).exp()
}

fn ratio_stats(vals: &[f64]) -> RatioStats {
    let min = vals.iter().copied().fold(f64::INFINITY, f64::min);
    let max = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let wins_below_1 = vals.iter().filter(|&&v| v < 1.0).count();
    RatioStats {
        gmean: gmean(vals),
        min,
        max,
        wins_below_1,
        total: vals.len(),
    }
}

fn exact_median(sorted: &[f64]) -> Option<f64> {
    let n = sorted.len();
    if n == 0 {
        return None;
    }
    if n % 2 == 1 {
        Some(sorted[n / 2])
    } else {
        Some(0.5 * (sorted[n / 2 - 1] + sorted[n / 2]))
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

fn eval_ic_arm(
    curve: &cryptanalysis_suite::cryptanalysis::cubic_fiber_cuberoot_ic::OrdCurve,
    mode: FactorBaseMode,
    target_m: usize,
    fb_seed: u64,
    probe_seed: u64,
    targets: &[(u64, u64, u64)],
) -> ArmCurveMetrics {
    let prep = prepare_cube_ic(curve, mode, target_m, fb_seed, probe_seed)
        .unwrap_or_else(|e| panic!("prepare_cube_ic({mode:?}) failed: {e}"));
    let rep = &prep.offline_report;

    let mut descent_sum = 0u64;
    let mut verify_sum = 0u64;
    let mut online_wall_sum = 0u64;
    let mut solved = 0usize;
    for (idx, &(secret_d, qx, qy)) in targets.iter().enumerate() {
        let t0 = Instant::now();
        let out = eval_point_split(&prep, qx, qy, probe_seed.wrapping_add(100_000 + idx as u64))
            .unwrap_or_else(|| panic!("eval_point failed for {mode:?} target {idx}"));
        let elapsed_us = t0.elapsed().as_micros() as u64;
        assert_eq!(out.scalar, secret_d, "scalar mismatch on {mode:?} target {idx}");
        descent_sum += out.descent_ops.total_work_muls();
        verify_sum += out.verify_ops.total_work_muls();
        online_wall_sum += elapsed_us;
        solved += 1;
    }

    let off_tot = rep.total_offline_ledger();
    let offline_work_muls = off_tot.total_work_muls();
    let nt = targets.len() as f64;
    let mean_online_descent_muls = descent_sum as f64 / nt;
    let mean_online_verify_muls = verify_sum as f64 / nt;
    let mean_online_work_muls = (descent_sum + verify_sum) as f64 / nt;
    let mean_online_wall_us = online_wall_sum as f64 / nt;
    let cold_single_target_work_muls = offline_work_muls as f64 + mean_online_work_muls;

    let fb_build_muls = rep.fb_build.mul_total();
    let pair_table_muls = rep.pair_table.mul_total();
    let rel_collect_muls = rep.rel_collect.mul_total();
    let la_muls = rep.linear_algebra.la_muls + rep.linear_algebra.la_invs;
    let la_cert_muls = rep.linear_algebra.mul_total();
    debug_assert_eq!(
        fb_build_muls + pair_table_muls + rel_collect_muls + la_muls + la_cert_muls,
        offline_work_muls
    );

    ArmCurveMetrics {
        m_points: rep.m_points,
        u_unknowns: rep.u_unknowns,
        full_fibers: rep.full_fibers,
        full_trees: rep.full_trees,
        peak_table_entries: rep.peak_table_entries,
        probes_tried: rep.probes_tried,
        fb_build_muls,
        pair_table_muls,
        rel_collect_muls,
        la_muls,
        la_cert_muls,
        offline_work_muls,
        mean_online_descent_muls,
        mean_online_verify_muls,
        mean_online_work_muls,
        cold_single_target_work_muls,
        offline_wall_us: rep.wall_us,
        mean_online_wall_us,
        targets_solved: solved,
    }
}

fn main() {
    let manifest_path =
        PathBuf::from("research/cuberoot_cubic_fiber_ecdlp_20261220/SEEDS.json");
    let raw = fs::read_to_string(&manifest_path)
        .unwrap_or_else(|e| panic!("cannot read {}: {e}", manifest_path.display()));
    let seeds: SeedsManifest = serde_json::from_str(&raw).expect("parse SEEDS.json");

    // 1. Exhaustive control curve (all nonzero scalars d in 1..r-1)
    let t_ex = Instant::now();
    let ctrl = generate_ordinary_prime_curve(
        seeds.exhaustive_control.bits,
        seeds.exhaustive_control.curve_seed,
    );
    let ctrl_m = cube_root_target_m(ctrl.p, seeds.scaling_ladder.factor_base_c_multiplier, 3);
    let ctrl_prep = prepare_cube_ic(
        &ctrl,
        FactorBaseMode::CubicFiber,
        ctrl_m,
        seeds.exhaustive_control.curve_seed,
        seeds.scaling_ladder.probe_stream_salt,
    )
    .expect("prepare exhaustive control curve");

    let mut dummy_ops = OpLedger::default();
    let mut cur = ctrl.g;
    let mut ctrl_passed = 0u64;
    let mut ctrl_desc_sum = 0u64;
    let mut ctrl_ver_sum = 0u64;
    for d in 1..ctrl.order {
        let AffinePt::Pt(qx, qy) = cur else {
            panic!("unexpected O at d={d}");
        };
        let out = eval_point_split(&ctrl_prep, qx, qy, 9_000_000 + d)
            .unwrap_or_else(|| panic!("exhaustive control failed at d={d}"));
        assert_eq!(out.scalar, d);
        ctrl_passed += 1;
        ctrl_desc_sum += out.descent_ops.total_work_muls();
        ctrl_ver_sum += out.verify_ops.total_work_muls();
        cur = ctrl.add(cur, ctrl.g, &mut dummy_ops);
    }
    let n_ctrl = (ctrl.order - 1) as f64;
    let exhaustive_control = ExhaustiveControlSummary {
        bits: seeds.exhaustive_control.bits,
        p: ctrl.p,
        order: ctrl.order,
        m_points: ctrl_prep.offline_report.m_points,
        u_unknowns: ctrl_prep.offline_report.u_unknowns,
        scalars_tested: ctrl.order - 1,
        scalars_passed: ctrl_passed,
        mean_online_descent_muls: ctrl_desc_sum as f64 / n_ctrl,
        mean_online_verify_muls: ctrl_ver_sum as f64 / n_ctrl,
        mean_online_work_muls: (ctrl_desc_sum + ctrl_ver_sum) as f64 / n_ctrl,
        wall_ms: t_ex.elapsed().as_millis() as u64,
    };
    eprintln!(
        "[CONTROL] b={} p={} r={} passed={}/{} descent={:.1} verify={:.1} ({} ms)",
        exhaustive_control.bits,
        exhaustive_control.p,
        exhaustive_control.order,
        exhaustive_control.scalars_passed,
        exhaustive_control.scalars_tested,
        exhaustive_control.mean_online_descent_muls,
        exhaustive_control.mean_online_verify_muls,
        exhaustive_control.wall_ms
    );

    // 2. Scaling ladder across bit rungs
    let mut curve_records = Vec::new();
    let mut rung_summaries = Vec::new();

    for &bits in &seeds.scaling_ladder.bit_rungs {
        let mut rung_records = Vec::new();
        for c_idx in 0..seeds.scaling_ladder.curves_per_rung {
            let c_seed = seeds
                .scaling_ladder
                .curve_stream_salt
                .wrapping_add((bits as u64) * 1000 + c_idx as u64);
            let curve = generate_ordinary_prime_curve(bits, c_seed);

            let mut t_rng = SplitMix64::new(
                seeds
                    .scaling_ladder
                    .target_stream_salt
                    .wrapping_add((bits as u64) * 1000 + c_idx as u64),
            );
            let mut targets = Vec::with_capacity(seeds.scaling_ladder.targets_per_curve);
            let mut tmp_ops = OpLedger::default();
            for _ in 0..seeds.scaling_ladder.targets_per_curve {
                let d = 1 + t_rng.next_range(curve.order - 1);
                let AffinePt::Pt(qx, qy) = curve.scalar_mul(d, curve.g, &mut tmp_ops) else {
                    unreachable!()
                };
                targets.push((d, qx, qy));
            }

            let m_fiber = cube_root_target_m(
                curve.p,
                seeds.scaling_ladder.factor_base_c_multiplier,
                3,
            );
            let m_tree = cube_root_target_m(
                curve.p,
                seeds.scaling_ladder.factor_base_c_multiplier,
                7,
            );

            let fb_seed = c_seed.wrapping_mul(31) ^ 0x55aa_1234;
            let probe_seed = seeds
                .scaling_ladder
                .probe_stream_salt
                .wrapping_add((bits as u64) * 1000 + c_idx as u64);

            let cubic_fiber = eval_ic_arm(
                &curve,
                FactorBaseMode::CubicFiber,
                m_fiber,
                fb_seed,
                probe_seed,
                &targets,
            );
            let secant_tree = eval_ic_arm(
                &curve,
                FactorBaseMode::CubicSecantTree,
                m_tree,
                fb_seed,
                probe_seed,
                &targets,
            );
            let standard_ic = eval_ic_arm(
                &curve,
                FactorBaseMode::Standard,
                m_fiber,
                fb_seed,
                probe_seed,
                &targets,
            );

            let mut rho_work_sum = 0u64;
            let mut rho_steps_sum = 0u64;
            let mut rho_wall_sum = 0u64;
            let mut rho_solved = 0usize;
            for (t_idx, &(secret_d, qx, qy)) in targets.iter().enumerate() {
                let r_seed = seeds
                    .scaling_ladder
                    .rho_stream_salt
                    .wrapping_add((bits as u64) * 100_000 + (c_idx as u64) * 1000 + t_idx as u64);
                let t0 = Instant::now();
                let (rec_d, r_ops, steps) = pollard_rho_neg_fold(&curve, qx, qy, r_seed)
                    .unwrap_or_else(|| panic!("rho failed on b={bits} c={c_idx} t={t_idx}"));
                let elapsed = t0.elapsed().as_micros() as u64;
                assert_eq!(rec_d, secret_d, "rho scalar mismatch");
                rho_work_sum += r_ops.total_work_muls();
                rho_steps_sum += steps;
                rho_wall_sum += elapsed;
                rho_solved += 1;
            }
            let nt = targets.len() as f64;
            let rho_mean_work_muls = rho_work_sum as f64 / nt;
            let rho_mean_steps = rho_steps_sum as f64 / nt;
            let rho_steps_over_sqrt_r = rho_mean_steps / (curve.order as f64).sqrt();
            let rho_mean_wall_us = rho_wall_sum as f64 / nt;

            let ratio_fiber_vs_std_cold =
                cubic_fiber.cold_single_target_work_muls / standard_ic.cold_single_target_work_muls;
            let ratio_fiber_vs_std_rel =
                cubic_fiber.rel_collect_muls as f64 / standard_ic.rel_collect_muls.max(1) as f64;
            let ratio_fiber_vs_std_la =
                cubic_fiber.la_muls as f64 / standard_ic.la_muls.max(1) as f64;
            let ratio_tree_vs_std_cold =
                secant_tree.cold_single_target_work_muls / standard_ic.cold_single_target_work_muls;
            let ratio_tree_vs_std_la =
                secant_tree.la_muls as f64 / standard_ic.la_muls.max(1) as f64;

            let crossover_n_fiber_vs_rho =
                if rho_mean_work_muls > cubic_fiber.mean_online_work_muls {
                    Some(
                        cubic_fiber.offline_work_muls as f64
                            / (rho_mean_work_muls - cubic_fiber.mean_online_work_muls),
                    )
                } else {
                    None
                };

            rung_records.push(CurveBenchRecord {
                bits,
                curve_idx: c_idx,
                p: curve.p,
                a: curve.a,
                b: curve.b,
                order: curve.order,
                cubic_fiber,
                secant_tree,
                standard_ic,
                rho_mean_work_muls,
                rho_mean_steps,
                rho_steps_over_sqrt_r,
                rho_mean_wall_us,
                rho_targets_solved: rho_solved,
                ratio_fiber_vs_std_cold,
                ratio_fiber_vs_std_rel,
                ratio_fiber_vs_std_la,
                ratio_tree_vs_std_cold,
                ratio_tree_vs_std_la,
                crossover_n_fiber_vs_rho,
            });
        }

        let nc = rung_records.len() as f64;
        let mean_order = rung_records.iter().map(|r| r.order as f64).sum::<f64>() / nc;
        let mean_rho_steps_over_sqrt_r =
            rung_records.iter().map(|r| r.rho_steps_over_sqrt_r).sum::<f64>() / nc;

        let gmean_fiber_cold = gmean(
            &rung_records
                .iter()
                .map(|r| r.cubic_fiber.cold_single_target_work_muls)
                .collect::<Vec<_>>(),
        );
        let gmean_tree_cold = gmean(
            &rung_records
                .iter()
                .map(|r| r.secant_tree.cold_single_target_work_muls)
                .collect::<Vec<_>>(),
        );
        let gmean_std_cold = gmean(
            &rung_records
                .iter()
                .map(|r| r.standard_ic.cold_single_target_work_muls)
                .collect::<Vec<_>>(),
        );
        let gmean_fiber_online_descent = gmean(
            &rung_records
                .iter()
                .map(|r| r.cubic_fiber.mean_online_descent_muls)
                .collect::<Vec<_>>(),
        );
        let gmean_fiber_online_verify = gmean(
            &rung_records
                .iter()
                .map(|r| r.cubic_fiber.mean_online_verify_muls)
                .collect::<Vec<_>>(),
        );
        let gmean_fiber_online_total = gmean(
            &rung_records
                .iter()
                .map(|r| r.cubic_fiber.mean_online_work_muls)
                .collect::<Vec<_>>(),
        );
        let gmean_rho_work = gmean(
            &rung_records
                .iter()
                .map(|r| r.rho_mean_work_muls)
                .collect::<Vec<_>>(),
        );

        let fiber_vs_std_cold = ratio_stats(
            &rung_records
                .iter()
                .map(|r| r.ratio_fiber_vs_std_cold)
                .collect::<Vec<_>>(),
        );
        let fiber_vs_std_rel = ratio_stats(
            &rung_records
                .iter()
                .map(|r| r.ratio_fiber_vs_std_rel)
                .collect::<Vec<_>>(),
        );
        let fiber_vs_std_la = ratio_stats(
            &rung_records
                .iter()
                .map(|r| r.ratio_fiber_vs_std_la)
                .collect::<Vec<_>>(),
        );
        let tree_vs_std_cold = ratio_stats(
            &rung_records
                .iter()
                .map(|r| r.ratio_tree_vs_std_cold)
                .collect::<Vec<_>>(),
        );
        let tree_vs_std_la = ratio_stats(
            &rung_records
                .iter()
                .map(|r| r.ratio_tree_vs_std_la)
                .collect::<Vec<_>>(),
        );

        let mut crossovers: Vec<f64> = rung_records
            .iter()
            .filter_map(|r| r.crossover_n_fiber_vs_rho)
            .collect();
        crossovers.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let median_crossover_n_vs_rho = exact_median(&crossovers);

        let rs = RungSummary {
            bits,
            curves: rung_records.len(),
            targets_total: rung_records.len() * seeds.scaling_ladder.targets_per_curve,
            mean_order,
            gmean_fiber_cold,
            gmean_tree_cold,
            gmean_std_cold,
            gmean_fiber_online_descent,
            gmean_fiber_online_verify,
            gmean_fiber_online_total,
            gmean_rho_work,
            mean_rho_steps_over_sqrt_r,
            fiber_vs_std_cold,
            fiber_vs_std_rel,
            fiber_vs_std_la,
            tree_vs_std_cold,
            tree_vs_std_la,
            gmean_gap_fiber_cold_to_rho: gmean_fiber_cold / gmean_rho_work,
            gmean_speedup_fiber_online_vs_rho: gmean_rho_work / gmean_fiber_online_total,
            median_crossover_n_vs_rho,
        };
        eprintln!(
            "[RUNG b={:2}] F/S cold={:.3}({}/{}) rel={:.3} la={:.3}({}/{}) | T/S cold={:.3}({}/{}) la={:.3}({}/{}) | desc={:.0}+ver={:.0} vs rho={:.0} (steps/sqrt_r={:.2}, cold_gap={:.2}x, N*={:?})",
            rs.bits,
            rs.fiber_vs_std_cold.gmean,
            rs.fiber_vs_std_cold.wins_below_1,
            rs.fiber_vs_std_cold.total,
            rs.fiber_vs_std_rel.gmean,
            rs.fiber_vs_std_la.gmean,
            rs.fiber_vs_std_la.wins_below_1,
            rs.fiber_vs_std_la.total,
            rs.tree_vs_std_cold.gmean,
            rs.tree_vs_std_cold.wins_below_1,
            rs.tree_vs_std_cold.total,
            rs.tree_vs_std_la.gmean,
            rs.tree_vs_std_la.wins_below_1,
            rs.tree_vs_std_la.total,
            rs.gmean_fiber_online_descent,
            rs.gmean_fiber_online_verify,
            rs.gmean_rho_work,
            rs.mean_rho_steps_over_sqrt_r,
            rs.gmean_gap_fiber_cold_to_rho,
            rs.median_crossover_n_vs_rho.map(|v| (v * 10.0).round() / 10.0),
        );
        rung_summaries.push(rs);
        curve_records.extend(rung_records);
    }

    let orders: Vec<f64> = rung_summaries.iter().map(|r| r.mean_order).collect();
    let scaling_fits = vec![
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_fiber_cold).collect::<Vec<_>>(),
            "CubicFiberIC_cold_work_muls",
        ),
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_tree_cold).collect::<Vec<_>>(),
            "CubicSecantTreeIC_cold_work_muls",
        ),
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_std_cold).collect::<Vec<_>>(),
            "StandardCube3IC_cold_work_muls",
        ),
        ols_log2_fit(
            &orders,
            &rung_summaries
                .iter()
                .map(|r| r.gmean_fiber_online_descent)
                .collect::<Vec<_>>(),
            "CubicFiberIC_online_descent_muls",
        ),
        ols_log2_fit(
            &orders,
            &rung_summaries
                .iter()
                .map(|r| r.gmean_fiber_online_total)
                .collect::<Vec<_>>(),
            "CubicFiberIC_online_total_muls",
        ),
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_rho_work).collect::<Vec<_>>(),
            "PollardRhoNegFold_work_muls",
        ),
    ];
    for fit in &scaling_fits {
        eprintln!(
            "[FIT] {:36} exponent={:.4}  R2={:.4}",
            fit.name, fit.slope, fit.r2
        );
    }

    let summary = FullBenchSummary {
        exhaustive_control,
        rung_summaries,
        scaling_fits,
        curve_records,
    };

    let out_path = PathBuf::from("research/cuberoot_cubic_fiber_ecdlp_20261220/results-summary.json");
    let json = serde_json::to_string_pretty(&summary).expect("serialize summary");
    fs::write(&out_path, json).expect("write results-summary.json");
    eprintln!("Wrote {}", out_path.display());
}
