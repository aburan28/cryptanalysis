#![forbid(unsafe_code)]

use glv_bestof2_fused_1mul::{solve_instance, Arm, SplitMix64, FROZEN_CURVES};

const N_SOLVES: usize = 200;
const BOOTSTRAP_B: usize = 10_000;

struct StreamSpec {
    name: &'static str,
    target_seed: u64,
    walk_seed: u64,
}

const STREAMS: [StreamSpec; 2] = [
    StreamSpec {
        name: "A",
        target_seed: 2026122241,
        walk_seed: 2026122251,
    },
    StreamSpec {
        name: "A_prime",
        target_seed: 2026122242,
        walk_seed: 2026122252,
    },
];

#[derive(Clone, Debug)]
struct CellData {
    steps: Vec<f64>,
    fpm: Vec<f64>,
    ops10: Vec<f64>,
    ops30: Vec<f64>,
    restarts: Vec<f64>,
    escapes: Vec<f64>,
    wall_ns: Vec<f64>,
    walk_ns: Vec<f64>,
    verified_ok: usize,
}

fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / (v.len() as f64)
}

fn ratio_bootstrap_ci(num: &[f64], den: &[f64], seed: u64) -> (f64, f64, f64) {
    let n = num.len();
    assert_eq!(n, den.len());
    let point = mean(num) / mean(den);
    let mut rng = SplitMix64::new(seed);
    let mut samples = Vec::with_capacity(BOOTSTRAP_B);
    for _ in 0..BOOTSTRAP_B {
        let mut s_num = 0.0f64;
        let mut s_den = 0.0f64;
        for _ in 0..n {
            let idx = rng.range(n as u64) as usize;
            s_num += num[idx];
            s_den += den[idx];
        }
        samples.push(s_num / s_den);
    }
    samples.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let lo = samples[(BOOTSTRAP_B as f64 * 0.025) as usize];
    let hi = samples[(BOOTSTRAP_B as f64 * 0.975) as usize];
    (point, lo, hi)
}

fn main() {
    let n_curves = FROZEN_CURVES.len();
    let n_arms = Arm::ALL.len();
    let mut cells: Vec<Vec<Vec<CellData>>> = Vec::new();
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;

    for (si, stream) in STREAMS.iter().enumerate() {
        let mut curve_vec = Vec::new();
        for (ci, curve) in FROZEN_CURVES.iter().enumerate() {
            let mut trng = SplitMix64::new(stream.target_seed ^ ((curve.bits as u64) << 16));
            let targets: Vec<_> = (0..N_SOLVES)
                .map(|_| {
                    let x = 1 + trng.range(curve.n - 1);
                    curve.mul_raw(x, curve.g)
                })
                .collect();

            let mut arm_vec = Vec::new();
            for (ai, arm) in Arm::ALL.iter().enumerate() {
                let mut steps = Vec::with_capacity(N_SOLVES);
                let mut fpm = Vec::with_capacity(N_SOLVES);
                let mut ops10 = Vec::with_capacity(N_SOLVES);
                let mut ops30 = Vec::with_capacity(N_SOLVES);
                let mut restarts = Vec::with_capacity(N_SOLVES);
                let mut escapes = Vec::with_capacity(N_SOLVES);
                let mut wall_ns = Vec::with_capacity(N_SOLVES);
                let mut walk_ns = Vec::with_capacity(N_SOLVES);
                let mut verified_ok = 0usize;

                for (ti, &q) in targets.iter().enumerate() {
                    let wseed = stream
                        .walk_seed
                        .wrapping_add((ci as u64) * 1_000_003)
                        .wrapping_add((ti as u64) * 97)
                        .wrapping_add((si as u64) * 17)
                        ^ ((ai as u64) * 0x517C_C1B7);
                    let res = solve_instance(curve, q, *arm, wseed);
                    assert!(
                        res.verified,
                        "verification failed for bits={} arm={}",
                        curve.bits,
                        arm.name()
                    );
                    verified_ok += 1;
                    total_solves += 1;
                    total_verified += 1;
                    steps.push(res.counters.steps as f64);
                    fpm.push(res.counters.fpm() as f64);
                    ops10.push(res.counters.ops10() as f64);
                    ops30.push(res.counters.ops30() as f64);
                    restarts.push(res.counters.restarts as f64);
                    escapes.push(res.counters.escapes as f64);
                    wall_ns.push(res.elapsed_ns as f64);
                    walk_ns.push(res.walk_ns as f64);
                }

                arm_vec.push(CellData {
                    steps,
                    fpm,
                    ops10,
                    ops30,
                    restarts,
                    escapes,
                    wall_ns,
                    walk_ns,
                    verified_ok,
                });
            }
            curve_vec.push(arm_vec);
        }
        cells.push(curve_vec);
    }

    // Pool top two bit-lengths {24, 26} across both streams (ci in {2, 3}, si in {0, 1}) -> n = 800/arm
    let mut pooled_steps: [Vec<f64>; 4] = Default::default();
    let mut pooled_wall: [Vec<f64>; 4] = Default::default();
    let mut pooled_walk: [Vec<f64>; 4] = Default::default();
    let mut pooled_ops30: [Vec<f64>; 4] = Default::default();
    for stream_cells in cells.iter().take(STREAMS.len()) {
        for curve_cells in stream_cells.iter().take(n_curves).skip(n_curves - 2) {
            for (ai, arm_cell) in curve_cells.iter().enumerate() {
                pooled_steps[ai].extend_from_slice(&arm_cell.steps);
                pooled_wall[ai].extend_from_slice(&arm_cell.wall_ns);
                pooled_walk[ai].extend_from_slice(&arm_cell.walk_ns);
                pooled_ops30[ai].extend_from_slice(&arm_cell.ops30);
            }
        }
    }

    let (full_s, full_s_lo, full_s_hi) =
        ratio_bootstrap_ci(&pooled_steps[1], &pooled_steps[0], 201);
    let (full_w, full_w_lo, full_w_hi) = ratio_bootstrap_ci(&pooled_wall[1], &pooled_wall[0], 202);
    let (full_wk, full_wk_lo, full_wk_hi) =
        ratio_bootstrap_ci(&pooled_walk[1], &pooled_walk[0], 204);
    let (full_o30, full_o30_lo, full_o30_hi) =
        ratio_bootstrap_ci(&pooled_ops30[1], &pooled_ops30[0], 203);

    let (f1_s, f1_s_lo, f1_s_hi) = ratio_bootstrap_ci(&pooled_steps[2], &pooled_steps[0], 301);
    let (f1_w, f1_w_lo, f1_w_hi) = ratio_bootstrap_ci(&pooled_wall[2], &pooled_wall[0], 302);
    let (f1_wk, f1_wk_lo, f1_wk_hi) = ratio_bootstrap_ci(&pooled_walk[2], &pooled_walk[0], 304);
    let (f1_o30, f1_o30_lo, f1_o30_hi) =
        ratio_bootstrap_ci(&pooled_ops30[2], &pooled_ops30[0], 303);
    let (f1_vs_full_o30, f1_vs_full_o30_lo, f1_vs_full_o30_hi) =
        ratio_bootstrap_ci(&pooled_ops30[2], &pooled_ops30[1], 305);

    let (k3_s, k3_s_lo, k3_s_hi) = ratio_bootstrap_ci(&pooled_steps[3], &pooled_steps[0], 401);
    let (k3_w, k3_w_lo, k3_w_hi) = ratio_bootstrap_ci(&pooled_wall[3], &pooled_wall[0], 402);
    let (k3_wk, k3_wk_lo, k3_wk_hi) = ratio_bootstrap_ci(&pooled_walk[3], &pooled_walk[0], 404);
    let (k3_o30, k3_o30_lo, k3_o30_hi) =
        ratio_bootstrap_ci(&pooled_ops30[3], &pooled_ops30[0], 403);

    let max_mean_restarts: f64 = (0..STREAMS.len())
        .flat_map(|si| (0..n_curves).flat_map(move |ci| (0..n_arms).map(move |ai| (si, ci, ai))))
        .map(|(si, ci, ai)| mean(&cells[si][ci][ai].restarts))
        .fold(0.0f64, f64::max);

    let pass_steps = f1_s < 0.94 && f1_s_hi < 0.98;
    let pass_wall = f1_w < 0.97 && f1_w_hi < 1.00;
    let pass_restarts = max_mean_restarts < 1.0;
    let pass_exact = total_verified == total_solves && total_solves == 6400;

    let verdict = if pass_steps && pass_wall && pass_restarts && pass_exact {
        "CONFIRMED"
    } else if pass_steps && pass_restarts && pass_exact {
        "REFUTED_WALL"
    } else if pass_restarts && pass_exact {
        "REFUTED_STEPS_AND_WALL"
    } else {
        "REFUTED"
    };

    println!("{{");
    println!("  \"experiment_id\": \"GLV-BESTOF2-FUSED-1MUL-20261222\",");
    println!("  \"total_solves\": {total_solves},");
    println!("  \"total_verified\": {total_verified},");
    println!("  \"n_solves_per_cell\": {N_SOLVES},");
    println!("  \"bootstrap_resamples\": {BOOTSTRAP_B},");
    println!("  \"verdict\": \"{verdict}\",");
    println!("  \"pass_steps\": {pass_steps},");
    println!("  \"pass_wall\": {pass_wall},");
    println!("  \"pass_restarts\": {pass_restarts},");
    println!("  \"pass_exact\": {pass_exact},");
    println!("  \"max_mean_restarts\": {max_mean_restarts:.6},");
    println!("  \"pooled_24_26\": {{");
    println!("    \"full_vs_glv6_steps\": {{\"ratio\": {full_s:.6}, \"ci_lo\": {full_s_lo:.6}, \"ci_hi\": {full_s_hi:.6}}},");
    println!("    \"full_vs_glv6_wall\": {{\"ratio\": {full_w:.6}, \"ci_lo\": {full_w_lo:.6}, \"ci_hi\": {full_w_hi:.6}}},");
    println!("    \"full_vs_glv6_walk\": {{\"ratio\": {full_wk:.6}, \"ci_lo\": {full_wk_lo:.6}, \"ci_hi\": {full_wk_hi:.6}}},");
    println!("    \"full_vs_glv6_ops30\": {{\"ratio\": {full_o30:.6}, \"ci_lo\": {full_o30_lo:.6}, \"ci_hi\": {full_o30_hi:.6}}},");
    println!("    \"fused_1mul_vs_glv6_steps\": {{\"ratio\": {f1_s:.6}, \"ci_lo\": {f1_s_lo:.6}, \"ci_hi\": {f1_s_hi:.6}}},");
    println!("    \"fused_1mul_vs_glv6_wall\": {{\"ratio\": {f1_w:.6}, \"ci_lo\": {f1_w_lo:.6}, \"ci_hi\": {f1_w_hi:.6}}},");
    println!("    \"fused_1mul_vs_glv6_walk\": {{\"ratio\": {f1_wk:.6}, \"ci_lo\": {f1_wk_lo:.6}, \"ci_hi\": {f1_wk_hi:.6}}},");
    println!("    \"fused_1mul_vs_glv6_ops30\": {{\"ratio\": {f1_o30:.6}, \"ci_lo\": {f1_o30_lo:.6}, \"ci_hi\": {f1_o30_hi:.6}}},");
    println!("    \"fused_1mul_vs_full_ops30\": {{\"ratio\": {f1_vs_full_o30:.6}, \"ci_lo\": {f1_vs_full_o30_lo:.6}, \"ci_hi\": {f1_vs_full_o30_hi:.6}}},");
    println!("    \"k3_vs_glv6_steps\": {{\"ratio\": {k3_s:.6}, \"ci_lo\": {k3_s_lo:.6}, \"ci_hi\": {k3_s_hi:.6}}},");
    println!("    \"k3_vs_glv6_wall\": {{\"ratio\": {k3_w:.6}, \"ci_lo\": {k3_w_lo:.6}, \"ci_hi\": {k3_w_hi:.6}}},");
    println!("    \"k3_vs_glv6_walk\": {{\"ratio\": {k3_wk:.6}, \"ci_lo\": {k3_wk_lo:.6}, \"ci_hi\": {k3_wk_hi:.6}}},");
    println!("    \"k3_vs_glv6_ops30\": {{\"ratio\": {k3_o30:.6}, \"ci_lo\": {k3_o30_lo:.6}, \"ci_hi\": {k3_o30_hi:.6}}}");
    println!("  }},");
    println!("  \"cells\": [");

    let total_cells = STREAMS.len() * n_curves * n_arms;
    let mut emitted = 0usize;
    for (si, stream) in STREAMS.iter().enumerate() {
        for (ci, curve) in FROZEN_CURVES.iter().enumerate() {
            let sqrt_n = (curve.n as f64).sqrt();
            for (ai, arm) in Arm::ALL.iter().enumerate() {
                let d = &cells[si][ci][ai];
                let m_steps = mean(&d.steps);
                let m_fpm = mean(&d.fpm);
                let m_ops10 = mean(&d.ops10);
                let m_ops30 = mean(&d.ops30);
                let m_restarts = mean(&d.restarts);
                let m_escapes = mean(&d.escapes);
                let m_wall = mean(&d.wall_ns);
                let m_walk = mean(&d.walk_ns);
                emitted += 1;
                let comma = if emitted < total_cells { "," } else { "" };
                println!(
                    "    {{\"stream\": \"{}\", \"bits\": {}, \"p\": {}, \"n\": {}, \"arm\": \"{}\", \"verified\": {}, \"n_solves\": {}, \"mean_steps\": {:.4}, \"steps_per_sqrt_n\": {:.6}, \"mean_fpm\": {:.4}, \"mean_ops10\": {:.4}, \"mean_ops30\": {:.4}, \"mean_restarts\": {:.4}, \"mean_escapes\": {:.4}, \"mean_wall_ns\": {:.2}, \"mean_walk_ns\": {:.2}}}{}",
                    stream.name, curve.bits, curve.p, curve.n, arm.name(), d.verified_ok, N_SOLVES, m_steps, m_steps / sqrt_n, m_fpm, m_ops10, m_ops30, m_restarts, m_escapes, m_wall, m_walk, comma
                );
            }
        }
    }
    println!("  ]");
    println!("}}");
}
