//! Frozen Benchmark Runner for Three Novel Non-Index-Calculus, Non-Smoothness
//! Base-Field ECDLP Algorithms (`CollinearCubeDualNeg`, `YFiberSynthWalk`,
//! `DivPolyResidueSearch`) vs `GenericStrideCubeRoot` and `PollardRhoNegFold`.

use cryptanalysis_suite::cryptanalysis::non_ic_cuberoot_ecdlp::{
    div_poly_residue_search, generate_ordinary_prime_curve, pollard_rho_neg_fold,
    y_fiber_synth_walk, AffinePt, CollinearCubeDualNeg, GenericStrideCubeRoot, OpLedger,
    SplitMix64,
};
use serde::{Deserialize, Serialize};
use std::fs;
use std::path::PathBuf;

#[derive(Deserialize)]
struct SeedsManifest {
    exhaustive_control: ControlSeed,
    ladder: LadderSeed,
}

#[derive(Deserialize)]
struct ControlSeed {
    bits: u32,
    curve_seed: u64,
}

#[derive(Deserialize)]
struct LadderSeed {
    bit_rungs: Vec<u32>,
    curves_per_rung: usize,
    targets_per_curve: usize,
    curve_stream_salt: u64,
    target_stream_salt: u64,
    rho_stream_salt: u64,
}

#[derive(Serialize)]
struct ControlSummary {
    bits: u32,
    p: u64,
    order: u64,
    collinear_passed: u64,
    divpoly_passed: u64,
    scalars_tested: u64,
    divpoly_muls_per_step: f64,
}

#[derive(Serialize)]
struct RungSummary {
    bits: u32,
    mean_order: f64,
    mean_collinear_entries: f64,
    mean_generic_entries: f64,
    ratio_entries_collinear_vs_generic: f64,
    gmean_collinear_offline_muls: f64,
    gmean_generic_offline_muls: f64,
    gmean_collinear_online_desc_muls: f64,
    gmean_generic_online_desc_muls: f64,
    ratio_online_collinear_vs_generic: f64,
    gmean_yfiber_walk_muls: f64,
    gmean_rho_muls: f64,
    ratio_yfiber_vs_rho: f64,
    total_synthesized_points: u64,
    solves_via_3way_fiber: u64,
    total_walk_solves: u64,
    mean_rho_steps_over_sqrt_r: f64,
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
    exhaustive_control: ControlSummary,
    rung_summaries: Vec<RungSummary>,
    scaling_fits: Vec<ScalingFit>,
}

fn gmean(vals: &[f64]) -> f64 {
    let s: f64 = vals.iter().map(|&v| v.max(1e-12).ln()).sum();
    (s / vals.len().max(1) as f64).exp()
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

fn main() {
    let raw = fs::read_to_string("research/non_ic_cuberoot_ecdlp_20261225/SEEDS.json")
        .expect("read SEEDS.json");
    let seeds: SeedsManifest = serde_json::from_str(&raw).expect("parse SEEDS.json");

    // 1. Exhaustive 11-bit control for CollinearCubeDualNeg and DivPolyResidueSearch
    let ctrl = generate_ordinary_prime_curve(
        seeds.exhaustive_control.bits,
        seeds.exhaustive_control.curve_seed,
    );
    let c_ctrl = CollinearCubeDualNeg::build(&ctrl).expect("ctrl collinear");
    let mut tmp = OpLedger::default();
    let mut cur = ctrl.g;
    let mut c_pass = 0u64;
    let mut d_pass = 0u64;
    let mut dp_muls_sum = 0u64;
    let mut dp_steps_sum = 0u64;
    for d in 1..ctrl.order {
        let AffinePt::Pt(qx, qy) = cur else {
            unreachable!()
        };
        let (rc, _, _) = c_ctrl.eval_point(qx, qy).expect("ctrl collinear");
        assert_eq!(rc, d);
        c_pass += 1;
        let (rd, dops, dsteps) = div_poly_residue_search(&ctrl, qx, qy).expect("ctrl divpoly");
        assert_eq!(rd, d);
        d_pass += 1;
        dp_muls_sum += dops.mul_total();
        dp_steps_sum += dsteps;
        cur = ctrl.add(cur, ctrl.g, &mut tmp);
    }
    let exhaustive_control = ControlSummary {
        bits: seeds.exhaustive_control.bits,
        p: ctrl.p,
        order: ctrl.order,
        collinear_passed: c_pass,
        divpoly_passed: d_pass,
        scalars_tested: ctrl.order - 1,
        divpoly_muls_per_step: dp_muls_sum as f64 / dp_steps_sum.max(1) as f64,
    };
    eprintln!(
        "[CONTROL] b={} p={} r={} collinear={}/{} divpoly={}/{} (divpoly={:.2} muls/step)",
        exhaustive_control.bits,
        exhaustive_control.p,
        exhaustive_control.order,
        exhaustive_control.collinear_passed,
        exhaustive_control.scalars_tested,
        exhaustive_control.divpoly_passed,
        exhaustive_control.scalars_tested,
        exhaustive_control.divpoly_muls_per_step,
    );

    // 2. Scaling ladder across b = 12..22
    let ld = &seeds.ladder;
    let mut rung_summaries = Vec::new();
    for &bits in &ld.bit_rungs {
        let mut orders = Vec::new();
        let mut c_entries = Vec::new();
        let mut g_entries = Vec::new();
        let mut c_off = Vec::new();
        let mut g_off = Vec::new();
        let mut c_on = Vec::new();
        let mut g_on = Vec::new();
        let mut yf_muls = Vec::new();
        let mut rho_muls = Vec::new();
        let mut rho_sr = Vec::new();
        let mut total_synth = 0u64;
        let mut solves_3way = 0u64;
        let mut total_walk_solves = 0u64;

        for c_idx in 0..ld.curves_per_rung {
            let c_seed = ld
                .curve_stream_salt
                .wrapping_add((bits as u64) * 1000 + c_idx as u64);
            let curve = generate_ordinary_prime_curve(bits, c_seed);

            let mut t_rng = SplitMix64::new(
                ld.target_stream_salt
                    .wrapping_add((bits as u64) * 1000 + c_idx as u64),
            );
            let mut targets = Vec::with_capacity(ld.targets_per_curve);
            let mut tmp_ops = OpLedger::default();
            for _ in 0..ld.targets_per_curve {
                let d = 1 + t_rng.next_range(curve.order - 1);
                let AffinePt::Pt(qx, qy) = curve.scalar_mul(d, curve.g, &mut tmp_ops) else {
                    unreachable!()
                };
                targets.push((d, qx, qy));
            }

            let c_solver = CollinearCubeDualNeg::build(&curve).expect("CollinearCubeDualNeg");
            let g_solver = GenericStrideCubeRoot::build(&curve).expect("GenericStrideCubeRoot");

            let mut c_desc_sum = 0u64;
            let mut g_desc_sum = 0u64;
            let mut yf_sum = 0u64;
            let mut rho_sum = 0u64;
            let mut rho_steps_sum = 0u64;

            for (t_idx, &(d, qx, qy)) in targets.iter().enumerate() {
                let (rc, cd, _) = c_solver.eval_point(qx, qy).expect("collinear");
                assert_eq!(rc, d);
                c_desc_sum += cd.mul_total();

                let (rg, gd, _) = g_solver.eval_point(qx, qy).expect("generic");
                assert_eq!(rg, d);
                g_desc_sum += gd.mul_total();

                let w_seed = ld
                    .rho_stream_salt
                    .wrapping_add((bits as u64) * 100_000 + (c_idx as u64) * 1000 + t_idx as u64);
                let yf = y_fiber_synth_walk(&curve, qx, qy, w_seed).expect("yfiber");
                assert_eq!(yf.scalar, d);
                yf_sum += yf.ops.mul_total();
                total_synth += yf.synthesized_points;
                if yf.solved_via_3way_fiber {
                    solves_3way += 1;
                }
                total_walk_solves += 1;

                let rh = pollard_rho_neg_fold(&curve, qx, qy, w_seed).expect("rho");
                assert_eq!(rh.scalar, d);
                rho_sum += rh.ops.mul_total();
                rho_steps_sum += rh.steps;
            }

            let nt = targets.len() as f64;
            orders.push(curve.order as f64);
            c_entries.push(c_solver.dual_table.len() as f64);
            g_entries.push(g_solver.table.len() as f64);
            c_off.push(c_solver.offline_ops.mul_total() as f64);
            g_off.push(g_solver.offline_ops.mul_total() as f64);
            c_on.push(c_desc_sum as f64 / nt);
            g_on.push(g_desc_sum as f64 / nt);
            yf_muls.push(yf_sum as f64 / nt);
            rho_muls.push(rho_sum as f64 / nt);
            rho_sr.push((rho_steps_sum as f64 / nt) / (curve.order as f64).sqrt());
        }

        let nc = orders.len() as f64;
        let mean_c_ent = c_entries.iter().sum::<f64>() / nc;
        let mean_g_ent = g_entries.iter().sum::<f64>() / nc;
        let gm_c_on = gmean(&c_on);
        let gm_g_on = gmean(&g_on);
        let gm_yf = gmean(&yf_muls);
        let gm_rho = gmean(&rho_muls);

        let rs = RungSummary {
            bits,
            mean_order: orders.iter().sum::<f64>() / nc,
            mean_collinear_entries: mean_c_ent,
            mean_generic_entries: mean_g_ent,
            ratio_entries_collinear_vs_generic: mean_c_ent / mean_g_ent,
            gmean_collinear_offline_muls: gmean(&c_off),
            gmean_generic_offline_muls: gmean(&g_off),
            gmean_collinear_online_desc_muls: gm_c_on,
            gmean_generic_online_desc_muls: gm_g_on,
            ratio_online_collinear_vs_generic: gm_c_on / gm_g_on,
            gmean_yfiber_walk_muls: gm_yf,
            gmean_rho_muls: gm_rho,
            ratio_yfiber_vs_rho: gm_yf / gm_rho,
            total_synthesized_points: total_synth,
            solves_via_3way_fiber: solves_3way,
            total_walk_solves,
            mean_rho_steps_over_sqrt_r: rho_sr.iter().sum::<f64>() / nc,
        };
        eprintln!(
            "[NON-IC b={:2}] Collinear/Gen tbl={:.3} ({:.0}/{:.0}) off={:.0}/{:.0} on={:.0}/{:.0} ({:.3}) | YFiber/Rho={:.3} (synth={}, 3way={}/{}, rho_s/√r={:.2})",
            rs.bits,
            rs.ratio_entries_collinear_vs_generic,
            rs.mean_collinear_entries,
            rs.mean_generic_entries,
            rs.gmean_collinear_offline_muls,
            rs.gmean_generic_offline_muls,
            rs.gmean_collinear_online_desc_muls,
            rs.gmean_generic_online_desc_muls,
            rs.ratio_online_collinear_vs_generic,
            rs.ratio_yfiber_vs_rho,
            rs.total_synthesized_points,
            rs.solves_via_3way_fiber,
            rs.total_walk_solves,
            rs.mean_rho_steps_over_sqrt_r,
        );
        rung_summaries.push(rs);
    }

    let orders: Vec<f64> = rung_summaries.iter().map(|r| r.mean_order).collect();
    let scaling_fits = vec![
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_collinear_offline_muls).collect::<Vec<_>>(),
            "CollinearCubeDualNeg_offline_muls",
        ),
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_collinear_online_desc_muls).collect::<Vec<_>>(),
            "CollinearCubeDualNeg_online_desc_muls",
        ),
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_yfiber_walk_muls).collect::<Vec<_>>(),
            "YFiberSynthWalk_muls",
        ),
        ols_log2_fit(
            &orders,
            &rung_summaries.iter().map(|r| r.gmean_rho_muls).collect::<Vec<_>>(),
            "PollardRhoNegFold_muls",
        ),
    ];
    for fit in &scaling_fits {
        eprintln!(
            "[FIT] {:38} exponent={:.4}  R2={:.4}",
            fit.name, fit.slope, fit.r2
        );
    }

    let summary = FullSummary {
        exhaustive_control,
        rung_summaries,
        scaling_fits,
    };
    let out_path = PathBuf::from("research/non_ic_cuberoot_ecdlp_20261225/results-summary.json");
    let json = serde_json::to_string(&summary).expect("serialize summary");
    fs::write(&out_path, format!("{json}\n")).expect("write results-summary.json");
    eprintln!("Wrote {}", out_path.display());
}
