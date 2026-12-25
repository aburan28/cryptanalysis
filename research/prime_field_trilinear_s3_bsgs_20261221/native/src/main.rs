#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::time::Instant;

use trilinear_s3_bsgs::{
    ceil_cbrt, generate_seeded_curve_and_targets, solve_batched_bsgs_sqrt,
    solve_cuberoot_s3_rank3_eval, solve_cuberoot_s3_subproduct, solve_plain_rho_brent,
    CoordinateInstance, SolveOutcome, INV_CHARGE_FP_OPS,
};

const ROOT_SEED: u64 = 2026122103;
const K_BITS_LADDER: [u32; 6] = [10, 12, 14, 16, 18, 20];
const CURVES_PER_K: u64 = 2;
const TARGETS_PER_CURVE: usize = 8;

const ARM_NAMES: [&str; 4] = [
    "plain_rho_brent",
    "batched_bsgs_sqrt",
    "cuberoot_s3_subproduct",
    "cuberoot_s3_rank3_eval",
];

#[derive(Clone, Debug)]
struct CellSummary {
    k_bits: u32,
    arm: &'static str,
    instances: usize,
    recovered: usize,
    mean_r: f64,
    mean_b: f64,
    mean_resultant_deg: f64,
    mean_group_ops: f64,
    mean_fp_mul: f64,
    mean_fp_add: f64,
    mean_fp_inv: f64,
    mean_total_fp_ops: f64,
    median_total_fp_ops: u64,
    set0_mean_total_fp_ops: f64,
    set1_mean_total_fp_ops: f64,
}

fn ols_log_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let lxs: Vec<f64> = xs.iter().map(|x| x.ln()).collect();
    let lys: Vec<f64> = ys.iter().map(|y| y.ln()).collect();
    let mx = lxs.iter().sum::<f64>() / lxs.len() as f64;
    let my = lys.iter().sum::<f64>() / lys.len() as f64;
    let num: f64 = lxs
        .iter()
        .zip(lys.iter())
        .map(|(x, y)| (x - mx) * (y - my))
        .sum();
    let den: f64 = lxs.iter().map(|x| (x - mx) * (x - mx)).sum();
    num / den
}

fn run_single_arm(arm: &str, inst: CoordinateInstance) -> SolveOutcome {
    match arm {
        "plain_rho_brent" => solve_plain_rho_brent(inst),
        "batched_bsgs_sqrt" | "batched_bsgs_sqrt_aa" => solve_batched_bsgs_sqrt(inst),
        "cuberoot_s3_subproduct" => solve_cuberoot_s3_subproduct(inst),
        "cuberoot_s3_rank3_eval" => solve_cuberoot_s3_rank3_eval(inst),
        other => panic!("unknown arm: {other}"),
    }
}

/// Runs a single deterministic paired seed `seed in 0..96` (or general `u64` mapped modulo 96)
/// for the Otto auto-research harness and emits integer JSON metrics.
fn run_otto_mode(arm: &str, seed: u64, out_path: Option<&str>) {
    // For the A/A negative control arm `batched_bsgs_sqrt_aa`, use curve_idx ^ 1 (the paired A/A curve
    // at the exact same k_bits and target slot) so the distribution is identical while testing instrument variance!
    let idx = (seed as usize) % (K_BITS_LADDER.len() * (CURVES_PER_K as usize) * TARGETS_PER_CURVE);
    let k_idx = idx / ((CURVES_PER_K as usize) * TARGETS_PER_CURVE);
    let rem = idx % ((CURVES_PER_K as usize) * TARGETS_PER_CURVE);
    let mut curve_idx = (rem / TARGETS_PER_CURVE) as u64;
    let target_idx = rem % TARGETS_PER_CURVE;
    if arm == "batched_bsgs_sqrt_aa" {
        curve_idx ^= 1;
    }

    let k_bits = K_BITS_LADDER[k_idx];
    let (curve, g, targets) =
        generate_seeded_curve_and_targets(ROOT_SEED, k_bits, curve_idx, TARGETS_PER_CURVE);
    let (d, q) = targets[target_idx];
    let inst = CoordinateInstance { curve, g, q };
    let out = run_single_arm(arm, inst);
    let verified = curve.scalar_mul_uncharged(out.d_hat, g) == q && out.d_hat == d;
    assert!(
        verified,
        "coordinate-only verification failed on arm={arm}, seed={seed}"
    );

    let json = format!(
        "{{\"k_bits\":{},\"r\":{},\"recovered\":1,\"group_ops\":{},\"fp_mul\":{},\"fp_add\":{},\"fp_inv\":{},\"total_fp_ops\":{},\"aux_degree\":{}}}\n",
        k_bits,
        curve.r,
        out.ledger.group_ops,
        out.ledger.fp_mul,
        out.ledger.fp_add,
        out.ledger.fp_inv,
        out.ledger.total_fp_ops(),
        out.aux_degree
    );
    if let Some(p) = out_path {
        fs::write(p, &json).expect("failed writing OTTO_METRICS");
    }
    print!("{json}");
}

fn run_full_corpus(out_path: &str) {
    let t0 = Instant::now();
    let mut cells: Vec<CellSummary> = Vec::new();
    let mut curve_manifest_json = Vec::new();

    for &k_bits in &K_BITS_LADDER {
        let mut curve_sets = Vec::new();
        for c_idx in 0..CURVES_PER_K {
            let (curve, g, targets) =
                generate_seeded_curve_and_targets(ROOT_SEED, k_bits, c_idx, TARGETS_PER_CURVE);
            let gx = match g {
                trilinear_s3_bsgs::Point::Affine { x, .. } => x,
                _ => 0,
            };
            let gy = match g {
                trilinear_s3_bsgs::Point::Affine { y, .. } => y,
                _ => 0,
            };
            curve_manifest_json.push(format!(
                "    {{\"k_bits\": {}, \"set_idx\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"r\": {}, \"trace\": {}, \"b_cbrt\": {}, \"gx\": {}, \"gy\": {}}}",
                k_bits,
                c_idx,
                curve.fp.p,
                curve.a,
                curve.b,
                curve.r,
                (curve.fp.p as i64 + 1) - (curve.r as i64),
                ceil_cbrt(curve.r),
                gx,
                gy
            ));
            curve_sets.push((curve, g, targets));
        }

        for &arm in &ARM_NAMES {
            let mut n = 0usize;
            let mut rec = 0usize;
            let mut sum_r = 0.0;
            let mut sum_b = 0.0;
            let mut sum_deg = 0.0;
            let mut sum_gops = 0.0;
            let mut sum_mul = 0.0;
            let mut sum_add = 0.0;
            let mut sum_inv = 0.0;
            let mut sum_tot = 0.0;
            let mut tot_list = Vec::with_capacity(16);
            let mut set_totals = [0.0f64; 2];
            let mut set_counts = [0usize; 2];

            for (set_idx, (curve, g, targets)) in curve_sets.iter().enumerate() {
                for &(d, q) in targets {
                    let inst = CoordinateInstance {
                        curve: *curve,
                        g: *g,
                        q,
                    };
                    let out = run_single_arm(arm, inst);
                    let ok = curve.scalar_mul_uncharged(out.d_hat, *g) == q && out.d_hat == d;
                    assert!(
                        ok,
                        "verification failure: arm={arm}, k_bits={k_bits}, d={d}, d_hat={}",
                        out.d_hat
                    );
                    rec += usize::from(ok);
                    n += 1;
                    sum_r += curve.r as f64;
                    sum_b += ceil_cbrt(curve.r) as f64;
                    sum_deg += out.aux_degree as f64;
                    sum_gops += out.ledger.group_ops as f64;
                    sum_mul += out.ledger.fp_mul as f64;
                    sum_add += out.ledger.fp_add as f64;
                    sum_inv += out.ledger.fp_inv as f64;
                    let tot = out.ledger.total_fp_ops();
                    sum_tot += tot as f64;
                    tot_list.push(tot);
                    set_totals[set_idx] += tot as f64;
                    set_counts[set_idx] += 1;
                }
            }
            tot_list.sort_unstable();
            let med = (tot_list[tot_list.len() / 2 - 1] + tot_list[tot_list.len() / 2]) / 2;
            let nf = n as f64;
            cells.push(CellSummary {
                k_bits,
                arm,
                instances: n,
                recovered: rec,
                mean_r: sum_r / nf,
                mean_b: sum_b / nf,
                mean_resultant_deg: sum_deg / nf,
                mean_group_ops: sum_gops / nf,
                mean_fp_mul: sum_mul / nf,
                mean_fp_add: sum_add / nf,
                mean_fp_inv: sum_inv / nf,
                mean_total_fp_ops: sum_tot / nf,
                median_total_fp_ops: med,
                set0_mean_total_fp_ops: set_totals[0] / set_counts[0] as f64,
                set1_mean_total_fp_ops: set_totals[1] / set_counts[1] as f64,
            });
        }
    }

    let wall_s = t0.elapsed().as_secs_f64();

    // Compute OLS exponents per arm over k=10..20 and k=12..20
    let mut fits_json = Vec::new();
    let mut falsifier_fired = false;

    for &arm in &ARM_NAMES {
        let arm_cells: Vec<&CellSummary> = cells.iter().filter(|c| c.arm == arm).collect();
        let rs_all: Vec<f64> = arm_cells.iter().map(|c| c.mean_r).collect();
        let gops_all: Vec<f64> = arm_cells.iter().map(|c| c.mean_group_ops).collect();
        let mul_all: Vec<f64> = arm_cells.iter().map(|c| c.mean_fp_mul).collect();
        let tot_all: Vec<f64> = arm_cells.iter().map(|c| c.mean_total_fp_ops).collect();
        let set0_all: Vec<f64> = arm_cells.iter().map(|c| c.set0_mean_total_fp_ops).collect();
        let set1_all: Vec<f64> = arm_cells.iter().map(|c| c.set1_mean_total_fp_ops).collect();
        let polylog_norm_all: Vec<f64> = arm_cells
            .iter()
            .map(|c| {
                let lg_b = c.mean_b.log2();
                c.mean_total_fp_ops / (lg_b * lg_b)
            })
            .collect();
        let log_r_norm_all: Vec<f64> = arm_cells
            .iter()
            .map(|c| c.mean_total_fp_ops / c.mean_r.log2())
            .collect();

        let g_exp_10_20 = ols_log_slope(&rs_all, &gops_all);
        let mul_exp_10_20 = ols_log_slope(&rs_all, &mul_all);
        let tot_exp_10_20 = ols_log_slope(&rs_all, &tot_all);
        let tot_exp_12_20 = ols_log_slope(&rs_all[1..], &tot_all[1..]);
        let g_exp_12_20 = ols_log_slope(&rs_all[1..], &gops_all[1..]);
        let set0_exp = ols_log_slope(&rs_all, &set0_all);
        let set1_exp = ols_log_slope(&rs_all, &set1_all);
        let aa_gap = (set0_exp - set1_exp).abs();
        let polylog_b2_exp_10_20 = ols_log_slope(&rs_all, &polylog_norm_all);
        let logr_norm_exp_10_20 = ols_log_slope(&rs_all, &log_r_norm_all);
        let total_rec: usize = arm_cells.iter().map(|c| c.recovered).sum();
        let total_inst: usize = arm_cells.iter().map(|c| c.instances).sum();

        if (arm == "cuberoot_s3_subproduct" || arm == "cuberoot_s3_rank3_eval")
            && tot_exp_12_20 < 0.48
        {
            falsifier_fired = true;
        }

        fits_json.push(format!(
            "    {{\n      \"arm\": \"{arm}\",\n      \"recovered\": {total_rec},\n      \"instances\": {total_inst},\n      \"group_ops_exp_10_20\": {:.6},\n      \"group_ops_exp_12_20\": {:.6},\n      \"fp_mul_exp_10_20\": {:.6},\n      \"total_fp_ops_exp_10_20\": {:.6},\n      \"total_fp_ops_exp_12_20\": {:.6},\n      \"total_fp_ops_div_log2B_sq_exp_10_20\": {:.6},\n      \"total_fp_ops_div_log2r_exp_10_20\": {:.6},\n      \"set0_total_fp_ops_exp_10_20\": {:.6},\n      \"set1_total_fp_ops_exp_10_20\": {:.6},\n      \"aa_exponent_gap\": {:.6}\n    }}",
            g_exp_10_20,
            g_exp_12_20,
            mul_exp_10_20,
            tot_exp_10_20,
            tot_exp_12_20,
            polylog_b2_exp_10_20,
            logr_norm_exp_10_20,
            set0_exp,
            set1_exp,
            aa_gap
        ));
    }

    let cells_json: Vec<String> = cells
        .iter()
        .map(|c| {
            let sqrt_r = c.mean_r.sqrt();
            format!(
                "    {{\n      \"k_bits\": {},\n      \"arm\": \"{}\",\n      \"instances\": {},\n      \"recovered\": {},\n      \"mean_r\": {:.2},\n      \"mean_b_cbrt\": {:.2},\n      \"mean_aux_degree\": {:.2},\n      \"mean_group_ops\": {:.2},\n      \"mean_fp_mul\": {:.2},\n      \"mean_fp_mul_over_sqrt_r\": {:.4},\n      \"mean_fp_add\": {:.2},\n      \"mean_fp_inv\": {:.2},\n      \"mean_total_fp_ops\": {:.2},\n      \"mean_total_fp_ops_over_sqrt_r\": {:.4},\n      \"median_total_fp_ops\": {},\n      \"set0_mean_total_fp_ops\": {:.2},\n      \"set1_mean_total_fp_ops\": {:.2}\n    }}",
                c.k_bits,
                c.arm,
                c.instances,
                c.recovered,
                c.mean_r,
                c.mean_b,
                c.mean_resultant_deg,
                c.mean_group_ops,
                c.mean_fp_mul,
                c.mean_fp_mul / sqrt_r,
                c.mean_fp_add,
                c.mean_fp_inv,
                c.mean_total_fp_ops,
                c.mean_total_fp_ops / sqrt_r,
                c.median_total_fp_ops,
                c.set0_mean_total_fp_ops,
                c.set1_mean_total_fp_ops
            )
        })
        .collect();

    let doc = format!(
        "{{\n  \"study_id\": \"TRILINEAR-S3-CUBE-ROOT-BSGS-20261221\",\n  \"root_seed\": {ROOT_SEED},\n  \"inv_charge_fp_ops\": {INV_CHARGE_FP_OPS},\n  \"total_instances_per_arm\": 96,\n  \"total_solves\": 384,\n  \"falsifier_threshold_exp_12_20\": 0.48,\n  \"falsifier_fired\": {falsifier_fired},\n  \"wall_seconds\": {:.6},\n  \"curves\": [\n{}\n  ],\n  \"scaling_fits\": [\n{}\n  ],\n  \"cells\": [\n{}\n  ]\n}}\n",
        wall_s,
        curve_manifest_json.join(",\n"),
        fits_json.join(",\n"),
        cells_json.join(",\n")
    );

    fs::write(out_path, &doc).expect("failed writing results-summary.json");
    println!("Wrote {out_path} in {wall_s:.3}s (falsifier_fired={falsifier_fired})");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut otto_arm: Option<String> = None;
    let mut seed: Option<u64> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                out_path = Some(args[i + 1].clone());
                i += 2;
            }
            "--otto-arm" => {
                otto_arm = Some(args[i + 1].clone());
                i += 2;
            }
            "--seed" => {
                seed = Some(args[i + 1].parse().expect("invalid --seed"));
                i += 2;
            }
            other => panic!("unexpected argument: {other}"),
        }
    }

    if let Some(arm) = otto_arm {
        let s = seed
            .or_else(|| env::var("OTTO_SEED").ok().and_then(|v| v.parse().ok()))
            .expect("missing --seed or OTTO_SEED");
        let metrics_file = out_path.or_else(|| env::var("OTTO_METRICS").ok());
        run_otto_mode(&arm, s, metrics_file.as_deref());
    } else {
        let out = out_path.unwrap_or_else(|| "results-summary.json".to_string());
        run_full_corpus(&out);
    }
}
