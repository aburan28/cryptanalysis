#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;

use rho_neg_escape_ablation::{
    bootstrap_ratio_ci, find_generic_curve, solve_rho, Arm, Rng,
};

const CURVE_GEN_SEED: u64 = 2026122201;
const STREAM_A_SEED: u64 = 2026122211;
const STREAM_A_PRIME_SEED: u64 = 2026122229;
const STEP_TABLE_SEED: u64 = 2026122237;
const BOOTSTRAP_SEED: u64 = 2026122243;
const BOOTSTRAP_RESAMPLES: usize = 2000;
const WALKERS: usize = 16;

fn dp_bits_for(bits: u32) -> u32 {
    match bits {
        20 => 4,
        22 => 5,
        24 => 6,
        _ => 4,
    }
}

#[derive(Clone, Debug)]
struct SolveObs {
    steps: u64,
    restarts: u64,
    escapes: u64,
    elapsed_ns: u64,
    verified: bool,
    matched_secret: bool,
}

fn mean_u64(xs: &[u64]) -> f64 {
    if xs.is_empty() {
        return 0.0;
    }
    xs.iter().map(|&v| v as f64).sum::<f64>() / (xs.len() as f64)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results/measurements.json");
    let mut solves_per_stream: usize = 200;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" if i + 1 < args.len() => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            "--solves" if i + 1 < args.len() => {
                solves_per_stream = args[i + 1].parse().expect("valid --solves");
                i += 2;
            }
            _ => {
                i += 1;
            }
        }
    }

    let bit_sizes = [20u32, 22, 24];
    let streams = [("A", STREAM_A_SEED), ("A_prime", STREAM_A_PRIME_SEED)];

    let mut curves_json = Vec::new();
    let mut cells_json = Vec::new();
    // Collect paired per-solve observations for pooled 22-24 bit comparisons
    let mut pooled_steps: [Vec<f64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut pooled_ns: [Vec<f64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut pooled_restarts: [Vec<f64>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut total_hangs = 0u64;
    let mut total_verified = 0u64;
    let mut total_solves = 0u64;

    for &bits in &bit_sizes {
        let curve = find_generic_curve(bits, CURVE_GEN_SEED);
        let dp_bits = dp_bits_for(bits);
        let sqrt_n = (curve.n as f64).sqrt();
        let ops30_scale = ((1u64 << 30) as f64 / (curve.n as f64)).sqrt();
        let j = curve.j_invariant();
        let (gx, gy) = match curve.g {
            rho_neg_escape_ablation::Point::Affine(x, y) => (x, y),
            _ => unreachable!(),
        };
        curves_json.push(format!(
            r#"    {{"bits": {}, "p": {}, "a": {}, "b": {}, "n": {}, "j": {}, "gx": {}, "gy": {}, "dp_bits": {}}}"#,
            bits, curve.p, curve.a, curve.b, curve.n, j, gx, gy, dp_bits
        ));
        eprintln!(
            "Curve {}b: p={}, n={}, j={}, dp_bits={}",
            bits, curve.p, curve.n, j, dp_bits
        );

        for &(stream_name, stream_seed) in &streams {
            let mut target_rng = Rng::new(stream_seed ^ ((bits as u64) << 16));
            let secrets: Vec<u64> = (0..solves_per_stream)
                .map(|_| 1 + target_rng.gen_range(curve.n - 1))
                .collect();
            let targets: Vec<_> = secrets.iter().map(|&s| curve.scalar_mul(s, curve.g)).collect();

            let mut arm_obs: [Vec<SolveObs>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];

            // Interleave arms per solve to cancel wall-clock drift / thermal noise
            for idx in 0..solves_per_stream {
                let secret = secrets[idx];
                let q = targets[idx];
                let step_seed = STEP_TABLE_SEED ^ ((bits as u64) << 24) ^ (idx as u64);
                let walk_seed = stream_seed
                    .wrapping_add((idx as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15))
                    ^ ((bits as u64) << 8);
                for (a_idx, &arm) in Arm::ALL.iter().enumerate() {
                    total_solves += 1;
                    match solve_rho(&curve, q, dp_bits, WALKERS, arm, step_seed, walk_seed) {
                        Some(res) => {
                            let matched = res.recovered == secret;
                            if res.verified && matched {
                                total_verified += 1;
                            }
                            arm_obs[a_idx].push(SolveObs {
                                steps: res.steps,
                                restarts: res.restarts,
                                escapes: res.escapes,
                                elapsed_ns: res.elapsed_ns,
                                verified: res.verified,
                                matched_secret: matched,
                            });
                            if bits >= 22 {
                                pooled_steps[a_idx].push(res.steps as f64);
                                pooled_ns[a_idx].push(res.elapsed_ns as f64);
                                pooled_restarts[a_idx].push(res.restarts as f64);
                            }
                        }
                        None => {
                            total_hangs += 1;
                        }
                    }
                }
            }

            for (a_idx, &arm) in Arm::ALL.iter().enumerate() {
                let obs = &arm_obs[a_idx];
                let steps: Vec<u64> = obs.iter().map(|o| o.steps).collect();
                let restarts: Vec<u64> = obs.iter().map(|o| o.restarts).collect();
                let escapes: Vec<u64> = obs.iter().map(|o| o.escapes).collect();
                let ns: Vec<u64> = obs.iter().map(|o| o.elapsed_ns).collect();
                let verified_cnt = obs.iter().filter(|o| o.verified && o.matched_secret).count();
                let hangs = solves_per_stream - obs.len();
                let m_steps = mean_u64(&steps);
                let m_restarts = mean_u64(&restarts);
                let m_escapes = mean_u64(&escapes);
                let m_ns = mean_u64(&ns);
                let steps_over_sqrt_n = m_steps / sqrt_n;
                let ops30 = m_steps * ops30_scale;
                cells_json.push(format!(
                    r#"    {{"bits": {}, "stream": "{}", "arm": "{}", "n_solves": {}, "verified": {}, "hangs": {}, "mean_steps": {:.4}, "steps_over_sqrt_n": {:.6}, "mean_restarts": {:.4}, "mean_escapes": {:.4}, "ops30": {:.2}, "mean_ns": {:.2}}}"#,
                    bits,
                    stream_name,
                    arm.name(),
                    solves_per_stream,
                    verified_cnt,
                    hangs,
                    m_steps,
                    steps_over_sqrt_n,
                    m_restarts,
                    m_escapes,
                    ops30,
                    m_ns
                ));
            }
        }
    }

    // Compute pooled 22-24 bit ratios with 95% bootstrap CIs
    let mut ratios_vs_plain = Vec::new();
    let mut ratios_vs_doubling = Vec::new();
    let mut falsifier_step_pass = true;
    let mut any_alt_beats_doubling = false;

    for (a_idx, &arm) in Arm::ALL.iter().enumerate() {
        let (st_pt, st_lo, st_hi) = bootstrap_ratio_ci(
            &pooled_steps[a_idx],
            &pooled_steps[0],
            BOOTSTRAP_RESAMPLES,
            BOOTSTRAP_SEED ^ (a_idx as u64),
        );
        let (ns_pt, ns_lo, ns_hi) = bootstrap_ratio_ci(
            &pooled_ns[a_idx],
            &pooled_ns[0],
            BOOTSTRAP_RESAMPLES,
            BOOTSTRAP_SEED ^ 0x100 ^ (a_idx as u64),
        );
        let mean_rst = pooled_restarts[a_idx].iter().sum::<f64>() / (pooled_restarts[a_idx].len() as f64);
        ratios_vs_plain.push(format!(
            r#"    {{"arm": "{}", "steps_ratio": {:.6}, "steps_ci_lo": {:.6}, "steps_ci_hi": {:.6}, "ns_ratio": {:.6}, "ns_ci_lo": {:.6}, "ns_ci_hi": {:.6}, "mean_restarts_22_24": {:.4}}}"#,
            arm.name(), st_pt, st_lo, st_hi, ns_pt, ns_lo, ns_hi, mean_rst
        ));
        if a_idx > 0 && st_pt >= 0.78 {
            falsifier_step_pass = false;
        }

        let (d_st_pt, d_st_lo, d_st_hi) = bootstrap_ratio_ci(
            &pooled_steps[a_idx],
            &pooled_steps[1],
            BOOTSTRAP_RESAMPLES,
            BOOTSTRAP_SEED ^ 0x200 ^ (a_idx as u64),
        );
        let (d_ns_pt, d_ns_lo, d_ns_hi) = bootstrap_ratio_ci(
            &pooled_ns[a_idx],
            &pooled_ns[1],
            BOOTSTRAP_RESAMPLES,
            BOOTSTRAP_SEED ^ 0x300 ^ (a_idx as u64),
        );
        ratios_vs_doubling.push(format!(
            r#"    {{"arm": "{}", "steps_ratio": {:.6}, "steps_ci_lo": {:.6}, "steps_ci_hi": {:.6}, "ns_ratio": {:.6}, "ns_ci_lo": {:.6}, "ns_ci_hi": {:.6}}}"#,
            arm.name(), d_st_pt, d_st_lo, d_st_hi, d_ns_pt, d_ns_lo, d_ns_hi
        ));
        if a_idx >= 2 && d_ns_pt < 0.96 && d_ns_hi < 0.99 {
            any_alt_beats_doubling = true;
        }
    }

    let json = format!(
        r#"{{
  "study_id": "RHO-NEG-ESCAPE-ABLATION-20261222",
  "walkers": {},
  "solves_per_stream": {},
  "bootstrap_resamples": {},
  "total_solves": {},
  "total_verified": {},
  "total_hangs": {},
  "falsifier_step_all_lt_0_78": {},
  "any_alt_beats_doubling_0_96_ci_0_99": {},
  "curves": [
{}
  ],
  "cells": [
{}
  ],
  "pooled_22_24_vs_plain": [
{}
  ],
  "pooled_22_24_vs_doubling": [
{}
  ]
}}
"#,
        WALKERS,
        solves_per_stream,
        BOOTSTRAP_RESAMPLES,
        total_solves,
        total_verified,
        total_hangs,
        falsifier_step_pass,
        any_alt_beats_doubling,
        curves_json.join(",\n"),
        cells_json.join(",\n"),
        ratios_vs_plain.join(",\n"),
        ratios_vs_doubling.join(",\n")
    );

    let out = Path::new(&out_path);
    if let Some(parent) = out.parent() {
        fs::create_dir_all(parent).expect("create results dir");
    }
    fs::write(out, &json).expect("write measurements.json");
    eprintln!(
        "Done: {}/{} verified, {} hangs, wrote {}",
        total_verified, total_solves, total_hangs, out_path
    );
}
