#![forbid(unsafe_code)]

//! Benchmark runner for `GLV6-BESTOFK-256BIT-COST-20261222`.
//! Measures real wall-clock `t_step(arm, W)` (ns/step) on 256-bit `secp256k1` `F_p` arithmetic
//! and combines with PR #3364's measured step ratios to evaluate the frozen falsifier.

use glv6_bestofk_256bit::{
    make_step_table, make_walkers, run_batch, Arm, BatchScratch, Counters, Fe, SplitMix64,
};
use std::env;
use std::fs;
use std::hint::black_box;
use std::path::PathBuf;
use std::time::Instant;

const SEED_A: u64 = 0x2026_1222_0001_0001;
const SEED_AP: u64 = 0x2026_1222_0002_0002;
const BATCH_WIDTHS: [usize; 4] = [16, 64, 256, 1024];
const TRIALS: usize = 5;
const WARMUP_BATCHES: usize = 4;
const STEPS_PER_TRIAL: usize = 16_384;
const TABLE_SIZE: usize = 32;

struct StepRatio {
    ratio: f64,
    ci_lo: f64,
    ci_hi: f64,
}

fn pr3364_step_ratio(arm: Arm) -> StepRatio {
    match arm {
        Arm::Glv6Only => StepRatio {
            ratio: 1.0,
            ci_lo: 1.0,
            ci_hi: 1.0,
        },
        Arm::Glv6BestOf2Full => StepRatio {
            ratio: 0.902836,
            ci_lo: 0.861855,
            ci_hi: 0.945826,
        },
        Arm::Glv6BestOf2Fused1Mul => StepRatio {
            ratio: 0.914861,
            ci_lo: 0.872299,
            ci_hi: 0.958817,
        },
        Arm::Glv6BestOfkFused1MulK3 => StepRatio {
            ratio: 0.811138,
            ci_lo: 0.772038,
            ci_hi: 0.851649,
        },
    }
}

fn mean(xs: &[f64]) -> f64 {
    xs.iter().sum::<f64>() / (xs.len() as f64)
}

fn median(xs: &[f64]) -> f64 {
    let mut v = xs.to_vec();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mid = v.len() / 2;
    if v.len() % 2 == 1 {
        v[mid]
    } else {
        0.5 * (v[mid - 1] + v[mid])
    }
}

fn min_val(xs: &[f64]) -> f64 {
    xs.iter().copied().fold(f64::INFINITY, f64::min)
}

fn bench_field_ops() -> (f64, f64, f64) {
    let mut rng = SplitMix64::new(SEED_A ^ 0xF1E1_D0F5);
    let mut a = Fe([
        rng.next_u64() | 1,
        rng.next_u64(),
        rng.next_u64(),
        rng.next_u64() & 0x7FFF_FFFF_FFFF_FFFF,
    ]);
    let b = Fe([
        rng.next_u64() | 3,
        rng.next_u64(),
        rng.next_u64(),
        rng.next_u64() & 0x7FFF_FFFF_FFFF_FFFF,
    ]);

    let n_mul = 200_000usize;
    let t0 = Instant::now();
    for _ in 0..n_mul {
        a = a.mul(b);
    }
    let t_mul = t0.elapsed().as_nanos() as f64 / (n_mul as f64);
    black_box(a);

    let n_sqr = 200_000usize;
    let t1 = Instant::now();
    for _ in 0..n_sqr {
        a = a.sqr();
    }
    let t_sqr = t1.elapsed().as_nanos() as f64 / (n_sqr as f64);
    black_box(a);

    let n_inv = 2_000usize;
    let t2 = Instant::now();
    for _ in 0..n_inv {
        a = a.inv();
    }
    let t_inv = t2.elapsed().as_nanos() as f64 / (n_inv as f64);
    black_box(a);

    (t_mul, t_sqr, t_inv)
}

#[derive(Clone, Debug)]
struct CellRecord {
    stream: &'static str,
    w: usize,
    arm: Arm,
    mean_ns: f64,
    median_ns: f64,
    min_ns: f64,
    muls_per_step: f64,
    sqrs_per_step: f64,
    invs_per_step: f64,
}

fn run_cell(stream: &'static str, seed: u64, w: usize, arm: Arm) -> CellRecord {
    let table = make_step_table(seed, TABLE_SIZE);
    let init_walkers = make_walkers(seed ^ ((w as u64) << 16) ^ 0xA5A5, w);
    let batches_per_trial = STEPS_PER_TRIAL / w;
    let mut scratch = BatchScratch::new(w);

    // Warmup
    let mut warm = init_walkers.clone();
    let mut wc = Counters::default();
    for _ in 0..WARMUP_BATCHES {
        run_batch(arm, &mut warm, &table, &mut scratch, &mut wc);
    }

    let mut trial_ns = Vec::with_capacity(TRIALS);
    let mut total_c = Counters::default();
    for t in 0..TRIALS {
        let mut walkers = init_walkers.clone();
        // Perturb walker index slightly per trial so trials aren't identical cache lines
        let offset = t % w;
        walkers.rotate_left(offset);
        let mut c = Counters::default();
        let start = Instant::now();
        for _ in 0..batches_per_trial {
            run_batch(arm, &mut walkers, &table, &mut scratch, &mut c);
        }
        let elapsed_ns = start.elapsed().as_nanos() as f64;
        trial_ns.push(elapsed_ns / (c.steps as f64));
        total_c.steps += c.steps;
        total_c.muls += c.muls;
        total_c.sqrs += c.sqrs;
        total_c.invs += c.invs;
    }

    let steps_f = total_c.steps as f64;
    CellRecord {
        stream,
        w,
        arm,
        mean_ns: mean(&trial_ns),
        median_ns: median(&trial_ns),
        min_ns: min_val(&trial_ns),
        muls_per_step: total_c.muls as f64 / steps_f,
        sqrs_per_step: total_c.sqrs as f64 / steps_f,
        invs_per_step: total_c.invs as f64 / steps_f,
    }
}

fn main() {
    let out_path = env::args()
        .nth(1)
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("../results/measurements.json"));
    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create results dir");
    }

    let (t_mul_ns, t_sqr_ns, t_inv_ns) = bench_field_ops();
    let inv_mul_eq = t_inv_ns / t_mul_ns;
    let sqr_mul_eq = t_sqr_ns / t_mul_ns;

    let mut cells = Vec::new();
    for &(stream, seed) in &[("A", SEED_A), ("A_prime", SEED_AP)] {
        for &w in &BATCH_WIDTHS {
            for arm in Arm::all() {
                cells.push(run_cell(stream, seed, w, arm));
            }
        }
    }

    // Stream A vs A' stability
    let mut max_stream_drift_pct = 0.0f64;
    for &w in &BATCH_WIDTHS {
        for arm in Arm::all() {
            let ca = cells
                .iter()
                .find(|c| c.stream == "A" && c.w == w && c.arm == arm)
                .unwrap();
            let cp = cells
                .iter()
                .find(|c| c.stream == "A_prime" && c.w == w && c.arm == arm)
                .unwrap();
            let drift = (ca.mean_ns - cp.mean_ns).abs() / (0.5 * (ca.mean_ns + cp.mean_ns)) * 100.0;
            if drift > max_stream_drift_pct {
                max_stream_drift_pct = drift;
            }
        }
    }

    // Pooled summary across Stream A + Stream A'
    let mut pooled_json = Vec::new();
    let mut falsifier_pass = false;
    let mut best_k_w256_1024_expected_cost = f64::INFINITY;
    let mut best_k_w256_1024_label = String::new();

    for &w in &BATCH_WIDTHS {
        let base_a = cells
            .iter()
            .find(|c| c.stream == "A" && c.w == w && c.arm == Arm::Glv6Only)
            .unwrap();
        let base_p = cells
            .iter()
            .find(|c| c.stream == "A_prime" && c.w == w && c.arm == Arm::Glv6Only)
            .unwrap();
        let base_ns = 0.5 * (base_a.mean_ns + base_p.mean_ns);

        for arm in Arm::all() {
            let ca = cells
                .iter()
                .find(|c| c.stream == "A" && c.w == w && c.arm == arm)
                .unwrap();
            let cp = cells
                .iter()
                .find(|c| c.stream == "A_prime" && c.w == w && c.arm == arm)
                .unwrap();
            let arm_ns = 0.5 * (ca.mean_ns + cp.mean_ns);
            let t_step_ratio = arm_ns / base_ns;
            let ratio_required = base_ns / arm_ns;
            let sr = pr3364_step_ratio(arm);
            let expected_cost_ratio = t_step_ratio * sr.ratio;
            let expected_cost_ci_lo = t_step_ratio * sr.ci_lo;
            let expected_cost_ci_hi = t_step_ratio * sr.ci_hi;

            if (w == 256 || w == 1024)
                && (arm == Arm::Glv6BestOf2Fused1Mul || arm == Arm::Glv6BestOfkFused1MulK3)
            {
                if expected_cost_ratio < best_k_w256_1024_expected_cost {
                    best_k_w256_1024_expected_cost = expected_cost_ratio;
                    best_k_w256_1024_label = format!("{}@W={}", arm.as_str(), w);
                }
                if expected_cost_ratio < 0.98 && expected_cost_ci_hi < 1.00 {
                    falsifier_pass = true;
                }
            }

            pooled_json.push(format!(
                "    {{\"w\": {}, \"arm\": \"{}\", \"k\": {}, \"mean_ns_per_step\": {:.4}, \"t_step_ratio\": {:.6}, \"ratio_required\": {:.6}, \"pr3364_step_ratio\": {:.6}, \"expected_cost_ratio\": {:.6}, \"expected_cost_ci_lo\": {:.6}, \"expected_cost_ci_hi\": {:.6}, \"muls_per_step\": {:.6}, \"sqrs_per_step\": {:.6}, \"invs_per_step\": {:.6}}}",
                w,
                arm.as_str(),
                arm.k(),
                arm_ns,
                t_step_ratio,
                ratio_required,
                sr.ratio,
                expected_cost_ratio,
                expected_cost_ci_lo,
                expected_cost_ci_hi,
                ca.muls_per_step,
                ca.sqrs_per_step,
                ca.invs_per_step,
            ));
        }
    }

    let cells_json: Vec<String> = cells
        .iter()
        .map(|c| {
            format!(
                "    {{\"stream\": \"{}\", \"w\": {}, \"arm\": \"{}\", \"mean_ns\": {:.4}, \"median_ns\": {:.4}, \"min_ns\": {:.4}, \"muls_per_step\": {:.6}, \"sqrs_per_step\": {:.6}, \"invs_per_step\": {:.6}}}",
                c.stream, c.w, c.arm.as_str(), c.mean_ns, c.median_ns, c.min_ns, c.muls_per_step, c.sqrs_per_step, c.invs_per_step
            )
        })
        .collect();

    let verdict = if falsifier_pass {
        "PASS"
    } else {
        "REFUTED_256BIT_WALL"
    };

    let json = format!(
        "{{\n  \"experiment_id\": \"GLV6-BESTOFK-256BIT-COST-20261222\",\n  \"curve\": \"secp256k1\",\n  \"trials_per_cell\": {},\n  \"steps_per_trial\": {},\n  \"verdict\": \"{}\",\n  \"falsifier_pass\": {},\n  \"best_target_label\": \"{}\",\n  \"best_target_expected_cost_ratio\": {:.6},\n  \"max_stream_drift_pct\": {:.4},\n  \"field_ops\": {{\n    \"t_mul_ns\": {:.4},\n    \"t_sqr_ns\": {:.4},\n    \"t_inv_ns\": {:.4},\n    \"sqr_mul_eq\": {:.4},\n    \"inv_mul_eq\": {:.4}\n  }},\n  \"pooled\": [\n{}\n  ],\n  \"cells\": [\n{}\n  ]\n}}\n",
        TRIALS,
        STEPS_PER_TRIAL,
        verdict,
        falsifier_pass,
        best_k_w256_1024_label,
        best_k_w256_1024_expected_cost,
        max_stream_drift_pct,
        t_mul_ns,
        t_sqr_ns,
        t_inv_ns,
        sqr_mul_eq,
        inv_mul_eq,
        pooled_json.join(",\n"),
        cells_json.join(",\n"),
    );

    fs::write(&out_path, json).expect("write measurements.json");
    println!(
        "GLV6-BESTOFK-256BIT-COST-20261222 verdict={} best={}({:.4}x) t_mul={:.2}ns t_sqr={:.2}ns t_inv={:.2}ns ({:.1} mul-eq) max_stream_drift={:.2}%",
        verdict,
        best_k_w256_1024_label,
        best_k_w256_1024_expected_cost,
        t_mul_ns,
        t_sqr_ns,
        t_inv_ns,
        inv_mul_eq,
        max_stream_drift_pct,
    );
}
