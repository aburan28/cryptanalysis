//! Panel 4: E2E Head-to-Head Benchmarks across 28 cold prime-order curves (12..18b, 112 targets):
//! W=16 negation Pollard rho vs O(log N) forward E(F_p) SLP vs O(1) Mobius control vs cold probes.

use std::time::Instant;

use crate::ec::{pollard_rho_w16, Curve, Point};
use crate::fp::{inv_mod, mul_mod, sub_mod, SplitMix64};
use crate::stats::{ols_fit, OlsFit};

#[derive(Clone, Debug)]
pub struct Panel4CurveRow {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub log2_order: f64,
    pub targets: usize,
    pub rho_verified: usize,
    pub rho_mean_steps: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_us: f64,
    pub rho_total_restarts: u32,
    pub rho_peak_ram_bytes: usize,
    pub fwd_daa_mean_ops30: f64,
    pub fwd_mont_mean_ops30: f64,
    pub mobius_ec_solves: usize,
    pub rho_over_fwd_ops30_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel4Output {
    pub rows: Vec<Panel4CurveRow>,
    pub curves_count: usize,
    pub total_targets: usize,
    pub total_rho_verified: usize,
    pub total_rho_restarts: u32,
    pub rho_peak_ram_bytes: usize,
    pub total_mobius_ec_solves: usize,
    pub rho_ops30_ols: OlsFit,
    pub rho_steps_ols: OlsFit,
    pub fwd_daa_ops30_ols: OlsFit,
    pub fwd_mont_ops30_ols: OlsFit,
    pub bits18_rho_over_fwd_ratio: f64,
}

/// Attempt Mobius degree-1 rational inversion fitted on (x(G)->1, x(2G)->2, x(3G)->3)
/// against cold E(F_p) targets Q = [k]G.
fn fit_and_eval_mobius_ec(curve: &Curve, target_x: u64) -> Option<u64> {
    let p = curve.p;
    let Point::Affine { x: x1, .. } = curve.gen else { return None };
    let Point::Affine { x: x2, .. } = curve.scalar_mul(2, curve.gen) else { return None };
    let Point::Affine { x: x3, .. } = curve.scalar_mul(3, curve.gen) else { return None };
    // Cross-ratio formula mapping (x1, x2, x3) -> (1, 2, 3):
    // (k - 1)*(2 - 3) / ((k - 3)*(2 - 1)) = (x - x1)*(x2 - x3) / ((x - x3)*(x2 - x1))
    // => (1 - k) / (k - 3) = R  =>  1 - k = R*k - 3*R  =>  k = (3*R + 1) / (R + 1)
    let num_r = mul_mod(sub_mod(target_x, x1, p), sub_mod(x2, x3, p), p);
    let den_r = mul_mod(sub_mod(target_x, x3, p), sub_mod(x2, x1, p), p);
    let inv_den_r = inv_mod(den_r, p)?;
    let r = mul_mod(num_r, inv_den_r, p);
    let num_k = (mul_mod(3, r, p) + 1) % p;
    let den_k = (r + 1) % p;
    let inv_den_k = inv_mod(den_k, p)?;
    Some(mul_mod(num_k, inv_den_k, p))
}

pub fn run_panel4(
    curves: &[Curve],
    targets_per_curve: &[Vec<(u64, Point)>],
    seed_walks: u64,
) -> Panel4Output {
    let mut rng_walks = SplitMix64::new(seed_walks);
    let mut rows = Vec::with_capacity(curves.len());

    let mut total_targets = 0usize;
    let mut total_rho_verified = 0usize;
    let mut total_rho_restarts = 0u32;
    let mut rho_peak_ram_bytes = 0usize;
    let mut total_mobius_ec_solves = 0usize;

    for (curve, targs) in curves.iter().zip(targets_per_curve.iter()) {
        let bits = 64 - curve.p.leading_zeros();
        let mut rho_verified = 0usize;
        let mut rho_steps_sum = 0.0;
        let mut rho_ops_sum = 0.0;
        let mut rho_us_sum = 0.0;
        let mut rho_restarts = 0u32;
        let mut fwd_daa_ops_sum = 0.0;
        let mut fwd_mont_ops_sum = 0.0;
        let mut mob_solves = 0usize;

        for &(k_true, q_pt) in targs {
            let t0 = Instant::now();
            let res = pollard_rho_w16(curve, q_pt, &mut rng_walks);
            let us = t0.elapsed().as_secs_f64() * 1e6;

            if res.verified && res.recovered_k == k_true {
                rho_verified += 1;
            }
            rho_steps_sum += res.steps as f64;
            rho_ops_sum += res.ops.ops30() as f64;
            rho_us_sum += us;
            rho_restarts += res.restarts;
            rho_peak_ram_bytes = rho_peak_ram_bytes.max(res.peak_ram_bytes);

            // Forward O(log N) SLPs on the exact same targets
            let (pt_daa, ops_daa, _, _, _) = curve.scalar_mul_daa(k_true, curve.gen);
            let (x_mont, ops_mont, _, _) = curve.scalar_mul_montgomery_xonly(k_true, curve.gen);
            assert_eq!(pt_daa, q_pt);
            if let Point::Affine { x: xq, .. } = q_pt {
                assert_eq!(x_mont, xq);
                if let Some(k_mob) = fit_and_eval_mobius_ec(curve, xq) {
                    let k_cand = k_mob % curve.order;
                    if k_cand == k_true && curve.scalar_mul(k_cand, curve.gen) == q_pt {
                        mob_solves += 1;
                    }
                }
            }
            fwd_daa_ops_sum += ops_daa.ops30() as f64;
            fwd_mont_ops_sum += ops_mont.ops30() as f64;
        }

        let nt = targs.len() as f64;
        let rho_mean_ops30 = rho_ops_sum / nt;
        let fwd_daa_mean_ops30 = fwd_daa_ops_sum / nt;
        let fwd_mont_mean_ops30 = fwd_mont_ops_sum / nt;

        total_targets += targs.len();
        total_rho_verified += rho_verified;
        total_rho_restarts += rho_restarts;
        total_mobius_ec_solves += mob_solves;

        rows.push(Panel4CurveRow {
            bits,
            p: curve.p,
            order: curve.order,
            log2_order: (curve.order as f64).log2(),
            targets: targs.len(),
            rho_verified,
            rho_mean_steps: rho_steps_sum / nt,
            rho_mean_ops30,
            rho_mean_us: rho_us_sum / nt,
            rho_total_restarts: rho_restarts,
            rho_peak_ram_bytes,
            fwd_daa_mean_ops30,
            fwd_mont_mean_ops30,
            mobius_ec_solves: mob_solves,
            rho_over_fwd_ops30_ratio: rho_mean_ops30 / fwd_daa_mean_ops30.max(1.0),
        });
    }

    let xs: Vec<f64> = rows.iter().map(|r| r.log2_order).collect();
    let rho_ops_ys: Vec<f64> = rows.iter().map(|r| r.rho_mean_ops30.log2()).collect();
    let rho_steps_ys: Vec<f64> = rows.iter().map(|r| r.rho_mean_steps.log2()).collect();
    let fwd_daa_ys: Vec<f64> = rows.iter().map(|r| r.fwd_daa_mean_ops30.log2()).collect();
    let fwd_mont_ys: Vec<f64> = rows.iter().map(|r| r.fwd_mont_mean_ops30.log2()).collect();

    let b18: Vec<f64> = rows
        .iter()
        .filter(|r| r.bits == 18)
        .map(|r| r.rho_over_fwd_ops30_ratio)
        .collect();
    let bits18_rho_over_fwd_ratio = if b18.is_empty() {
        0.0
    } else {
        b18.iter().sum::<f64>() / (b18.len() as f64)
    };

    Panel4Output {
        curves_count: rows.len(),
        rows,
        total_targets,
        total_rho_verified,
        total_rho_restarts,
        rho_peak_ram_bytes,
        total_mobius_ec_solves,
        rho_ops30_ols: ols_fit(&xs, &rho_ops_ys),
        rho_steps_ols: ols_fit(&xs, &rho_steps_ys),
        fwd_daa_ops30_ols: ols_fit(&xs, &fwd_daa_ys),
        fwd_mont_ops30_ols: ols_fit(&xs, &fwd_mont_ys),
        bits18_rho_over_fwd_ratio,
    }
}
