#![forbid(unsafe_code)]

use std::time::Instant;

use crate::lll::{gaussian_heuristic_from_log_det, invert_matrix_mod_q, solve_lwe_kannan_and_babai};
use crate::prng::{ols_slope, sample_prime_bits, SplitMix64};

#[derive(Clone, Debug)]
pub struct Panel1LowNoiseRow {
    pub prime_idx: usize,
    pub bits: u32,
    pub q: u64,
    pub bound_b: i64,
    pub err_norm: f64,
    pub gh_qary: f64,
    pub err_over_gh: f64,
    pub gh_over_err: f64,
    pub usvp_gap: f64,
    pub recovered_exact: bool,
    pub recovered_by_kannan: bool,
    pub recovered_by_babai: bool,
    pub kannan_swaps: u64,
    pub total_lll_ops: u64,
    pub wall_us: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1PhaseCell {
    pub b_ratio: f64,
    pub trials: usize,
    pub recovered_exact: usize,
    pub recovered_kannan: usize,
    pub recovered_babai: usize,
    pub recovery_rate: f64,
    pub mean_err_over_gh: f64,
    pub mean_usvp_gap: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub low_noise_rows: Vec<Panel1LowNoiseRow>,
    pub phase_cells: Vec<Panel1PhaseCell>,
    pub total_primes: usize,
    pub low_noise_verified: usize,
    pub low_noise_kannan_verified: usize,
    pub low_noise_babai_verified: usize,
    pub ols_ops_slope: f64,
    pub ols_ops_se: f64,
    pub mean_err_over_gh: f64,
    pub mean_gh_over_err: f64,
    pub mean_usvp_gap: f64,
    pub phase_total_trials: usize,
    pub phase_low_rate: f64,
    pub phase_high_rate: f64,
    pub mem_bytes: usize,
}

struct LweInstance {
    a_mat: Vec<Vec<u64>>,
    a1_inv: Vec<Vec<u64>>,
    s: Vec<u64>,
    e: Vec<i64>,
    b_vec: Vec<u64>,
}

fn generate_lwe_instance(
    rng: &mut SplitMix64,
    q: u64,
    n: usize,
    m: usize,
    bound_b: i64,
) -> LweInstance {
    // Draw A with invertible top n x n block A_1 mod q.
    let (a_mat, a1_inv) = loop {
        let mut a = vec![vec![0u64; n]; m];
        for row in &mut a {
            for entry in row.iter_mut() {
                *entry = rng.next_range(q);
            }
        }
        let a1: Vec<Vec<u64>> = a[..n].to_vec();
        if let Some(inv) = invert_matrix_mod_q(&a1, q) {
            break (a, inv);
        }
    };
    let s: Vec<u64> = (0..n).map(|_| rng.next_range(q)).collect();
    let e: Vec<i64> = (0..m).map(|_| rng.next_signed(bound_b)).collect();
    let qi = q as i128;
    let mut b_vec = vec![0u64; m];
    for i in 0..m {
        let mut acc = 0i128;
        for j in 0..n {
            acc += (a_mat[i][j] as i128) * (s[j] as i128);
        }
        acc += e[i] as i128;
        b_vec[i] = acc.rem_euclid(qi) as u64;
    }
    LweInstance {
        a_mat,
        a1_inv,
        s,
        e,
        b_vec,
    }
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel1(
    seed_primes: u64,
    seed_instances: u64,
    seed_phase: u64,
    bit_schedule: &[u32],
    n: usize,
    m: usize,
    low_noise_exp: f64,
    phase_b_ratios: &[f64],
) -> Panel1Output {
    let mut rng_p = SplitMix64::new(seed_primes);
    let mut rng_inst = SplitMix64::new(seed_instances);
    let mut rng_phase = SplitMix64::new(seed_phase);

    let primes: Vec<(u32, u64)> = bit_schedule
        .iter()
        .map(|&bits| (bits, sample_prime_bits(&mut rng_p, bits)))
        .collect();

    let mut low_noise_rows = Vec::with_capacity(primes.len());
    let mut xs = Vec::with_capacity(primes.len());
    let mut ys = Vec::with_capacity(primes.len());

    for (idx, &(bits, q)) in primes.iter().enumerate() {
        let bound_b = ((q as f64).powf(low_noise_exp).floor() as i64).max(1);
        let inst = generate_lwe_instance(&mut rng_inst, q, n, m, bound_b);
        let err_norm = inst
            .e
            .iter()
            .map(|&v| (v as f64) * (v as f64))
            .sum::<f64>()
            .sqrt()
            .max(1e-9);
        let t0 = Instant::now();
        let outcome = solve_lwe_kannan_and_babai(
            &inst.a_mat,
            &inst.a1_inv,
            &inst.b_vec,
            q,
            bound_b as i128,
            &inst.s,
        );
        let wall_us = t0.elapsed().as_secs_f64() * 1e6;

        let err_over_gh = err_norm / outcome.gh_qary;
        let gh_over_err = outcome.gh_qary / err_norm;
        let total_ops = outcome.kannan_swaps.max(1) + (m as u64);

        xs.push((q as f64).log2());
        ys.push((total_ops as f64).log2());

        low_noise_rows.push(Panel1LowNoiseRow {
            prime_idx: idx,
            bits,
            q,
            bound_b,
            err_norm,
            gh_qary: outcome.gh_qary,
            err_over_gh,
            gh_over_err,
            usvp_gap: outcome.usvp_gap,
            recovered_exact: outcome.recovered_s.is_some(),
            recovered_by_kannan: outcome.recovered_by_kannan,
            recovered_by_babai: outcome.recovered_by_babai,
            kannan_swaps: outcome.kannan_swaps,
            total_lll_ops: total_ops,
            wall_us,
        });
    }

    let (ols_ops_slope, _intercept, ols_ops_se) = ols_slope(&xs, &ys);
    let total_primes = low_noise_rows.len();
    let low_noise_verified = low_noise_rows.iter().filter(|r| r.recovered_exact).count();
    let low_noise_kannan_verified = low_noise_rows
        .iter()
        .filter(|r| r.recovered_by_kannan)
        .count();
    let low_noise_babai_verified = low_noise_rows
        .iter()
        .filter(|r| r.recovered_by_babai)
        .count();
    let mean_err_over_gh =
        low_noise_rows.iter().map(|r| r.err_over_gh).sum::<f64>() / (total_primes as f64);
    let mean_gh_over_err =
        low_noise_rows.iter().map(|r| r.gh_over_err).sum::<f64>() / (total_primes as f64);
    let mean_usvp_gap =
        low_noise_rows.iter().map(|r| r.usvp_gap).sum::<f64>() / (total_primes as f64);

    // Phase-transition cliff sweep across all 24 primes x 10 B_ratios = 240 instances.
    let mut phase_cells = Vec::with_capacity(phase_b_ratios.len());
    let rms_factor = ((m as f64) / 3.0).sqrt();

    for &b_ratio in phase_b_ratios {
        let mut rec_exact = 0usize;
        let mut rec_kannan = 0usize;
        let mut rec_babai = 0usize;
        let mut sum_err_gh = 0.0f64;
        let mut sum_gap = 0.0f64;

        for &(_bits, q) in &primes {
            let gh = gaussian_heuristic_from_log_det(m, ((m - n) as f64) * (q as f64).ln());
            let max_b = (q / 2 - 1) as i64;
            let bound_b = ((b_ratio * gh / rms_factor).round() as i64).clamp(1, max_b);
            let inst = generate_lwe_instance(&mut rng_phase, q, n, m, bound_b);
            let err_norm = inst
                .e
                .iter()
                .map(|&v| (v as f64) * (v as f64))
                .sum::<f64>()
                .sqrt();
            let outcome = solve_lwe_kannan_and_babai(
                &inst.a_mat,
                &inst.a1_inv,
                &inst.b_vec,
                q,
                bound_b as i128,
                &inst.s,
            );
            if outcome.recovered_s.is_some() {
                rec_exact += 1;
            }
            if outcome.recovered_by_kannan {
                rec_kannan += 1;
            }
            if outcome.recovered_by_babai {
                rec_babai += 1;
            }
            sum_err_gh += err_norm / outcome.gh_qary;
            sum_gap += outcome.usvp_gap;
        }
        let trials = primes.len();
        phase_cells.push(Panel1PhaseCell {
            b_ratio,
            trials,
            recovered_exact: rec_exact,
            recovered_kannan: rec_kannan,
            recovered_babai: rec_babai,
            recovery_rate: (rec_exact as f64) / (trials as f64),
            mean_err_over_gh: sum_err_gh / (trials as f64),
            mean_usvp_gap: sum_gap / (trials as f64),
        });
    }

    let phase_total_trials = phase_cells.iter().map(|c| c.trials).sum();
    let phase_low_rate = phase_cells
        .iter()
        .find(|c| (c.b_ratio - 0.10).abs() < 1e-9)
        .map(|c| c.recovery_rate)
        .unwrap_or(0.0);
    let phase_high_rate = phase_cells
        .iter()
        .last()
        .map(|c| c.recovery_rate)
        .unwrap_or(0.0);

    // Peak RAM for (m+1) x (m+1) i128 basis + f64 Gram-Schmidt buffers:
    let dim_k = m + 1;
    let mem_bytes = dim_k * dim_k * (16 + 16);

    Panel1Output {
        low_noise_rows,
        phase_cells,
        total_primes,
        low_noise_verified,
        low_noise_kannan_verified,
        low_noise_babai_verified,
        ols_ops_slope,
        ols_ops_se,
        mean_err_over_gh,
        mean_gh_over_err,
        mean_usvp_gap,
        phase_total_trials,
        phase_low_rate,
        phase_high_rate,
        mem_bytes,
    }
}
