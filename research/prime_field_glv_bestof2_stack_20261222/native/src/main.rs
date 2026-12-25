#![forbid(unsafe_code)]

use glv_bestof2_stack::{solve_instance, Arm, SplitMix64, FROZEN_CURVES};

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
        target_seed: 2026122201,
        walk_seed: 2026122211,
    },
    StreamSpec {
        name: "A_prime",
        target_seed: 2026122202,
        walk_seed: 2026122212,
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
                let mut verified_ok = 0usize;

                for (ti, &q) in targets.iter().enumerate() {
                    let wseed = stream
                        .walk_seed
                        .wrapping_add((ci as u64) * 1_000_003)
                        .wrapping_add((ti as u64) * 97)
                        .wrapping_add((si as u64) * 17)
                        ^ ((ai as u64) * 0x517C_C1B7);
                    let res = solve_instance(curve, q, *arm, wseed);
                    assert!(res.verified, "verification failed for bits={} arm={}", curve.bits, arm.name());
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
                }

                arm_vec.push(CellData {
                    steps,
                    fpm,
                    ops10,
                    ops30,
                    restarts,
                    escapes,
                    wall_ns,
                    verified_ok,
                });
            }
            curve_vec.push(arm_vec);
        }
        cells.push(curve_vec);
    }

    // Pool {20, 22}-bit solves across both streams (ci in {2, 3}, si in {0, 1}) -> n = 800/arm
    let mut pooled_steps: [Vec<f64>; 5] = Default::default();
    let mut pooled_wall: [Vec<f64>; 5] = Default::default();
    let mut pooled_ops10: [Vec<f64>; 5] = Default::default();
    let mut pooled_ops30: [Vec<f64>; 5] = Default::default();
    for stream_cells in cells.iter().take(2) {
        for curve_cells in stream_cells.iter().take(4).skip(2) {
            for (ai, arm_cell) in curve_cells.iter().enumerate() {
                pooled_steps[ai].extend_from_slice(&arm_cell.steps);
                pooled_wall[ai].extend_from_slice(&arm_cell.wall_ns);
                pooled_ops10[ai].extend_from_slice(&arm_cell.ops10);
                pooled_ops30[ai].extend_from_slice(&arm_cell.ops30);
            }
        }
    }

    let (gb_vs_g_steps, gb_vs_g_steps_lo, gb_vs_g_steps_hi) =
        ratio_bootstrap_ci(&pooled_steps[4], &pooled_steps[2], 101);
    let (gb_vs_g_wall, gb_vs_g_wall_lo, gb_vs_g_wall_hi) =
        ratio_bootstrap_ci(&pooled_wall[4], &pooled_wall[2], 102);
    let (gb_vs_g_ops10, gb_vs_g_ops10_lo, gb_vs_g_ops10_hi) =
        ratio_bootstrap_ci(&pooled_ops10[4], &pooled_ops10[2], 103);
    let (gb_vs_g_ops30, gb_vs_g_ops30_lo, gb_vs_g_ops30_hi) =
        ratio_bootstrap_ci(&pooled_ops30[4], &pooled_ops30[2], 104);

    let g_over_p_steps = mean(&pooled_steps[2]) / mean(&pooled_steps[0]);
    let b_over_p_steps = mean(&pooled_steps[3]) / mean(&pooled_steps[0]);
    let gb_over_p_steps = mean(&pooled_steps[4]) / mean(&pooled_steps[0]);
    let stack_ratio_steps = gb_over_p_steps / (g_over_p_steps * b_over_p_steps);

    let g_over_p_wall = mean(&pooled_wall[2]) / mean(&pooled_wall[0]);
    let b_over_p_wall = mean(&pooled_wall[3]) / mean(&pooled_wall[0]);
    let gb_over_p_wall = mean(&pooled_wall[4]) / mean(&pooled_wall[0]);
    let stack_ratio_wall = gb_over_p_wall / (g_over_p_wall * b_over_p_wall);

    let max_mean_restarts_gb: f64 = (0..2)
        .flat_map(|si| (0..4).map(move |ci| (si, ci)))
        .map(|(si, ci)| mean(&cells[si][ci][4].restarts))
        .fold(0.0f64, f64::max);

    let pass_steps = gb_vs_g_steps < 0.95 && gb_vs_g_steps_hi < 0.98;
    let pass_wall = gb_vs_g_wall < 0.95 && gb_vs_g_wall_hi < 0.98;
    let pass_restarts = max_mean_restarts_gb < 1.0;
    let pass_exact = total_verified == total_solves && total_solves == 8000;
    let verdict = if pass_steps && pass_wall && pass_restarts && pass_exact {
        "CONFIRMED"
    } else if pass_steps && pass_restarts && pass_exact {
        "INCONCLUSIVE_WALL"
    } else {
        "REFUTED"
    };

    // Emit clean JSON
    println!("{{");
    println!("  \"experiment_id\": \"GLV-BESTOF2-STACK-20261222\",");
    println!("  \"total_solves\": {total_solves},");
    println!("  \"total_verified\": {total_verified},");
    println!("  \"n_solves_per_cell\": {N_SOLVES},");
    println!("  \"bootstrap_resamples\": {BOOTSTRAP_B},");
    println!("  \"verdict\": \"{verdict}\",");
    println!("  \"pooled_20_22\": {{");
    println!("    \"glv6_bestof2_vs_glv6_steps\": {{\"ratio\": {gb_vs_g_steps:.6}, \"ci_lo\": {gb_vs_g_steps_lo:.6}, \"ci_hi\": {gb_vs_g_steps_hi:.6}}},");
    println!("    \"glv6_bestof2_vs_glv6_wall\": {{\"ratio\": {gb_vs_g_wall:.6}, \"ci_lo\": {gb_vs_g_wall_lo:.6}, \"ci_hi\": {gb_vs_g_wall_hi:.6}}},");
    println!("    \"glv6_bestof2_vs_glv6_ops10\": {{\"ratio\": {gb_vs_g_ops10:.6}, \"ci_lo\": {gb_vs_g_ops10_lo:.6}, \"ci_hi\": {gb_vs_g_ops10_hi:.6}}},");
    println!("    \"glv6_bestof2_vs_glv6_ops30\": {{\"ratio\": {gb_vs_g_ops30:.6}, \"ci_lo\": {gb_vs_g_ops30_lo:.6}, \"ci_hi\": {gb_vs_g_ops30_hi:.6}}},");
    println!("    \"glv6_over_plain_steps\": {g_over_p_steps:.6},");
    println!("    \"bestof2_over_plain_steps\": {b_over_p_steps:.6},");
    println!("    \"glv6_bestof2_over_plain_steps\": {gb_over_p_steps:.6},");
    println!("    \"stack_ratio_steps\": {stack_ratio_steps:.6},");
    println!("    \"glv6_over_plain_wall\": {g_over_p_wall:.6},");
    println!("    \"bestof2_over_plain_wall\": {b_over_p_wall:.6},");
    println!("    \"glv6_bestof2_over_plain_wall\": {gb_over_p_wall:.6},");
    println!("    \"stack_ratio_wall\": {stack_ratio_wall:.6},");
    println!("    \"max_mean_restarts_glv6_bestof2\": {max_mean_restarts_gb:.6}");
    println!("  }},");
    println!("  \"cells\": [");

    let total_cells = STREAMS.len() * FROZEN_CURVES.len() * Arm::ALL.len();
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
                emitted += 1;
                let comma = if emitted < total_cells { "," } else { "" };
                println!(
                    "    {{\"stream\": \"{}\", \"bits\": {}, \"p\": {}, \"n\": {}, \"arm\": \"{}\", \"verified\": {}, \"n_solves\": {}, \"mean_steps\": {:.4}, \"steps_per_sqrt_n\": {:.6}, \"mean_fpm\": {:.4}, \"mean_ops10\": {:.4}, \"mean_ops30\": {:.4}, \"mean_restarts\": {:.4}, \"mean_escapes\": {:.4}, \"mean_wall_ns\": {:.2}}}{}",
                    stream.name, curve.bits, curve.p, curve.n, arm.name(), d.verified_ok, N_SOLVES, m_steps, m_steps / sqrt_n, m_fpm, m_ops10, m_ops30, m_restarts, m_escapes, m_wall, comma
                );
            }
        }
    }
    println!("  ]");
    println!("}}");
}
