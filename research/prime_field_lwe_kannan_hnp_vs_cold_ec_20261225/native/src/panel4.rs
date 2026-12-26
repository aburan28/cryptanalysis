#![forbid(unsafe_code)]

use std::time::Instant;

use crate::ec::{ecdsa_sign, pollard_rho_w16, Curve};
use crate::lll::solve_hnp_kannan_and_babai;
use crate::panel1::Panel1Output;
use crate::panel2::Panel2Output;
use crate::panel3::Panel3Output;
use crate::prng::{mod_add, mod_inv, mod_mul, mod_sub, ols_slope, SplitMix64};

#[derive(Clone, Debug)]
pub struct ColdRhoBitSummary {
    pub bits: u32,
    pub curves: usize,
    pub trials: usize,
    pub verified: usize,
    pub mean_ec_ops: f64,
    pub mean_s_rho: f64,
    pub mean_wall_us: f64,
    pub total_restarts: u32,
}

#[derive(Clone, Debug)]
pub struct BenchmarkArm {
    pub name: &'static str,
    pub regime: &'static str,
    pub trials: usize,
    pub verified: usize,
    pub curves_solved: usize,
    pub curves_total: usize,
    pub ols_slope: f64,
    pub ols_se: f64,
    pub mean_ops: f64,
    pub mean_wall_us: f64,
    pub mem_bytes: usize,
}

#[derive(Clone, Debug)]
pub struct Panel4Output {
    pub cold_rho_total_trials: usize,
    pub cold_rho_total_verified: usize,
    pub cold_rho_ols_slope: f64,
    pub cold_rho_ols_se: f64,
    pub cold_rho_mean_s: f64,
    pub cold_rho_total_restarts: u32,
    pub cold_rho_by_bits: Vec<ColdRhoBitSummary>,
    pub cold_unbiased_hnp_trials: usize,
    pub cold_unbiased_hnp_solved: usize,
    pub cold_unbiased_hnp_curves_solved: usize,
    pub arms: Vec<BenchmarkArm>,
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel4(
    seed_cold_rho: u64,
    seed_cold_unb: u64,
    cold_curves: &[Curve],
    cold_rho_targets_per_curve: usize,
    cold_unb_trials_per_curve: usize,
    m_sigs: usize,
    p1: &Panel1Output,
    p2: &Panel2Output,
    p3: &Panel3Output,
) -> Panel4Output {
    let mut rng_rho = SplitMix64::new(seed_cold_rho);
    let mut rng_unb = SplitMix64::new(seed_cold_unb);

    let mut rho_xs = Vec::with_capacity(cold_curves.len());
    let mut rho_ys = Vec::with_capacity(cold_curves.len());
    let mut rho_total_trials = 0usize;
    let mut rho_total_verified = 0usize;
    let mut rho_total_restarts = 0u32;
    let mut rho_s_sum = 0.0f64;
    let mut rho_ops_all = 0.0f64;
    let mut rho_wall_all = 0.0f64;
    let mut rho_mem_bytes = 576usize;

    struct BitAgg {
        bits: u32,
        curves: usize,
        trials: usize,
        verified: usize,
        ops_sum: f64,
        s_sum: f64,
        wall_sum: f64,
        restarts: u32,
    }
    let mut by_bits: Vec<BitAgg> = Vec::new();

    for curve in cold_curves {
        let n = curve.order;
        let sqrt_n = (n as f64).sqrt();
        let mut c_ops = 0u64;
        let mut c_wall = 0.0f64;
        let mut c_ver = 0usize;
        let mut c_res = 0u32;

        for _ in 0..cold_rho_targets_per_curve {
            let k = rng_rho.next_inclusive(2, n - 2);
            let q_pt = curve.scalar_mul(k, curve.g);
            let rseed = rng_rho.next_u64();
            let t0 = Instant::now();
            let res = pollard_rho_w16(curve, q_pt, rseed);
            c_wall += t0.elapsed().as_secs_f64() * 1e6;
            c_ops += res.ec_ops;
            c_res += res.restarts;
            rho_mem_bytes = res.mem_bytes;
            rho_total_trials += 1;
            rho_total_restarts += res.restarts;
            rho_s_sum += (res.ec_ops as f64) / sqrt_n;
            if res.verified && res.recovered == Some(k) {
                c_ver += 1;
                rho_total_verified += 1;
            }
        }
        let tf = cold_rho_targets_per_curve as f64;
        let mean_c_ops = (c_ops as f64) / tf;
        rho_xs.push((n as f64).log2());
        rho_ys.push(mean_c_ops.log2());
        rho_ops_all += c_ops as f64;
        rho_wall_all += c_wall;

        if let Some(entry) = by_bits.iter_mut().find(|e| e.bits == curve.bits) {
            entry.curves += 1;
            entry.trials += cold_rho_targets_per_curve;
            entry.verified += c_ver;
            entry.ops_sum += c_ops as f64;
            entry.s_sum += (c_ops as f64) / sqrt_n;
            entry.wall_sum += c_wall;
            entry.restarts += c_res;
        } else {
            by_bits.push(BitAgg {
                bits: curve.bits,
                curves: 1,
                trials: cold_rho_targets_per_curve,
                verified: c_ver,
                ops_sum: c_ops as f64,
                s_sum: (c_ops as f64) / sqrt_n,
                wall_sum: c_wall,
                restarts: c_res,
            });
        }
    }

    let (cold_rho_ols_slope, _, cold_rho_ols_se) = ols_slope(&rho_xs, &rho_ys);
    let cold_rho_by_bits: Vec<ColdRhoBitSummary> = by_bits
        .into_iter()
        .map(|agg| {
            let tf = agg.trials as f64;
            ColdRhoBitSummary {
                bits: agg.bits,
                curves: agg.curves,
                trials: agg.trials,
                verified: agg.verified,
                mean_ec_ops: agg.ops_sum / tf,
                mean_s_rho: agg.s_sum / tf,
                mean_wall_us: agg.wall_sum / tf,
                total_restarts: agg.restarts,
            }
        })
        .collect();

    // Cold unbiased-ECDSA HNP probe across all 28 cold curves x 10 trials = 280 trials:
    let mut cold_unb_trials = 0usize;
    let mut cold_unb_solved = 0usize;
    let mut cold_unb_curves_solved = 0usize;
    let mut cold_unb_ops_sum = 0.0f64;
    let mut cold_unb_wall_sum = 0.0f64;

    for curve in cold_curves {
        let n = curve.order;
        let mut c_solved = 0usize;
        for _ in 0..cold_unb_trials_per_curve {
            let d = rng_unb.next_inclusive(2, n - 2);
            let q_pt = curve.scalar_mul(d, curve.g);
            let mut sigs = Vec::with_capacity(m_sigs);
            while sigs.len() < m_sigs {
                let h = rng_unb.next_inclusive(1, n - 1);
                let k = rng_unb.next_inclusive(1, n - 1);
                if let Some(sig) = ecdsa_sign(curve, d, h, k) {
                    sigs.push(sig);
                }
            }
            let rows: Vec<(u64, u64)> = sigs
                .iter()
                .map(|sig| {
                    let s_inv = mod_inv(sig.s, n).expect("s invertible");
                    let t = mod_mul(sig.r, s_inv, n);
                    let a = mod_mul(sig.h, s_inv, n);
                    let u = mod_add(mod_sub(0, a, n), n / 2, n);
                    (t, u)
                })
                .collect();
            let t0 = Instant::now();
            let out = solve_hnp_kannan_and_babai(curve, q_pt, &rows, 1);
            cold_unb_wall_sum += t0.elapsed().as_secs_f64() * 1e6;
            cold_unb_ops_sum += (out.kannan_swaps + out.kannan_ec_ops) as f64;
            cold_unb_trials += 1;
            if out.verified {
                c_solved += 1;
                cold_unb_solved += 1;
            }
        }
        if c_solved > 0 {
            cold_unb_curves_solved += 1;
        }
    }

    let p1_mean_ops = p1
        .low_noise_rows
        .iter()
        .map(|r| r.total_lll_ops as f64)
        .sum::<f64>()
        / (p1.total_primes as f64);
    let p1_mean_wall = p1.low_noise_rows.iter().map(|r| r.wall_us).sum::<f64>()
        / (p1.total_primes as f64);

    let p2_mean_ops = p2
        .rows
        .iter()
        .map(|r| r.biased_total_ops as f64)
        .sum::<f64>()
        / (p2.total_curves as f64);
    let p2_mean_wall = p2.rows.iter().map(|r| r.biased_wall_us).sum::<f64>()
        / (p2.total_curves as f64);

    let p3b_mean_ops = p3.rows.iter().map(|r| r.mean_lll_swaps_3b).sum::<f64>()
        / (p3.total_curves as f64);
    let p3b_mean_wall = p3.rows.iter().map(|r| r.mean_wall_us_3b).sum::<f64>()
        / (p3.total_curves as f64);

    let arms = vec![
        BenchmarkArm {
            name: "lwe_kannan_lll_o1_control",
            regime: "Positive Control A (LWE 12..22b, n=4, m=8)",
            trials: p1.total_primes,
            verified: p1.low_noise_verified,
            curves_solved: p1.low_noise_verified,
            curves_total: p1.total_primes,
            ols_slope: p1.ols_ops_slope,
            ols_se: p1.ols_ops_se,
            mean_ops: p1_mean_ops,
            mean_wall_us: p1_mean_wall,
            mem_bytes: p1.mem_bytes,
        },
        BenchmarkArm {
            name: "ecdsa_biased_hnp_lll_o1_control",
            regime: "Positive Control B (Biased ECDSA HNP 14..22b, m=6)",
            trials: p2.total_curves,
            verified: p2.biased_recovered,
            curves_solved: p2.biased_recovered,
            curves_total: p2.total_curves,
            ols_slope: p2.biased_ops_ols_slope,
            ols_se: p2.biased_ops_ols_se,
            mean_ops: p2_mean_ops,
            mean_wall_us: p2_mean_wall,
            mem_bytes: p2.mem_bytes,
        },
        BenchmarkArm {
            name: "cold_ec_pollard_rho_w16_neg",
            regime: "Generic Baseline (Cold E(F_p) 12..18b, W=16 rho)",
            trials: rho_total_trials,
            verified: rho_total_verified,
            curves_solved: cold_curves.len(),
            curves_total: cold_curves.len(),
            ols_slope: cold_rho_ols_slope,
            ols_se: cold_rho_ols_se,
            mean_ops: rho_ops_all / (rho_total_trials as f64),
            mean_wall_us: rho_wall_all / (rho_total_trials as f64),
            mem_bytes: rho_mem_bytes,
        },
        BenchmarkArm {
            name: "cold_ec_coord_lwe_kannan_probe",
            regime: "Cold Probe A (Coord-LWE Kannan-LLL 12..18b, m=6)",
            trials: p3.total_trials_3b,
            verified: p3.total_solved_3b,
            curves_solved: p3.curves_solved_3b,
            curves_total: p3.total_curves,
            ols_slope: 0.0,
            ols_se: 0.0,
            mean_ops: p3b_mean_ops,
            mean_wall_us: p3b_mean_wall,
            mem_bytes: p3.mem_bytes,
        },
        BenchmarkArm {
            name: "cold_ec_unbiased_hnp_probe",
            regime: "Cold Probe B (Unbiased ECDSA HNP 12..18b, m=6)",
            trials: cold_unb_trials,
            verified: cold_unb_solved,
            curves_solved: cold_unb_curves_solved,
            curves_total: cold_curves.len(),
            ols_slope: 0.0,
            ols_se: 0.0,
            mean_ops: cold_unb_ops_sum / (cold_unb_trials as f64),
            mean_wall_us: cold_unb_wall_sum / (cold_unb_trials as f64),
            mem_bytes: p2.mem_bytes,
        },
    ];

    Panel4Output {
        cold_rho_total_trials: rho_total_trials,
        cold_rho_total_verified: rho_total_verified,
        cold_rho_ols_slope,
        cold_rho_ols_se,
        cold_rho_mean_s: rho_s_sum / (rho_total_trials as f64),
        cold_rho_total_restarts: rho_total_restarts,
        cold_rho_by_bits,
        cold_unbiased_hnp_trials: cold_unb_trials,
        cold_unbiased_hnp_solved: cold_unb_solved,
        cold_unbiased_hnp_curves_solved: cold_unb_curves_solved,
        arms,
    }
}
