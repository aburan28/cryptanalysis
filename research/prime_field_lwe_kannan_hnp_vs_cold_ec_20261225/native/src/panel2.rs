#![forbid(unsafe_code)]

use std::time::Instant;

use crate::ec::{ecdsa_sign, ecdsa_verify, generate_curve, pollard_rho_w16, Curve};
use crate::lll::solve_hnp_kannan_and_babai;
use crate::prng::{mod_add, mod_inv, mod_mul, mod_sub, ols_slope, SplitMix64};

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub nonce_bound: u64,
    pub zero_msb_bits: f64,
    pub biased_sigs_verified: usize,
    pub biased_recovered: bool,
    pub biased_kannan: bool,
    pub biased_babai: bool,
    pub biased_kannan_swaps: u64,
    pub biased_ec_ops: u64,
    pub biased_total_ops: u64,
    pub biased_wall_us: f64,
    pub biased_gh_over_target: f64,
    pub biased_usvp_gap: f64,
    pub unbiased_sigs_verified: usize,
    pub unbiased_recovered: bool,
    pub unbiased_gh_over_target: f64,
    pub unbiased_v1_over_gh: f64,
    pub unbiased_usvp_gap: f64,
    pub rho_verified: usize,
    pub rho_mean_ec_ops: f64,
    pub rho_mean_wall_us: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Output {
    pub rows: Vec<Panel2CurveRow>,
    pub total_curves: usize,
    pub total_biased_sigs: usize,
    pub total_biased_sigs_verified: usize,
    pub biased_recovered: usize,
    pub biased_kannan_recovered: usize,
    pub biased_babai_recovered: usize,
    pub unbiased_recovered: usize,
    pub rho_total_trials: usize,
    pub rho_total_verified: usize,
    pub biased_ops_ols_slope: f64,
    pub biased_ops_ols_se: f64,
    pub rho_ops_ols_slope: f64,
    pub rho_ops_ols_se: f64,
    pub speedup_22b_ops: f64,
    pub speedup_22b_ec_ops: f64,
    pub mean_biased_gh_over_target: f64,
    pub mean_biased_usvp_gap: f64,
    pub mean_unbiased_gh_over_target: f64,
    pub mean_unbiased_v1_over_gh: f64,
    pub mean_unbiased_usvp_gap: f64,
    pub mem_bytes: usize,
}

fn build_ecdsa_hnp_rows(
    curve: &Curve,
    sigs: &[crate::ec::EcdsaSig],
    center_shift: u64,
) -> Vec<(u64, u64)> {
    let n = curve.order;
    sigs.iter()
        .map(|sig| {
            let s_inv = mod_inv(sig.s, n).expect("s invertible mod prime N");
            // s_i * k_i = h_i + r_i * d (mod N)
            // => k_i = (r_i * s_i^{-1}) * d + (h_i * s_i^{-1}) (mod N)
            // Let t_i = r_i * s_i^{-1} mod N, u_i = (-h_i * s_i^{-1} + center_shift) mod N.
            // Then t_i * d - u_i = k_i - center_shift = c_i (mod N), |c_i| <= bound / 2.
            let t = mod_mul(sig.r, s_inv, n);
            let a = mod_mul(sig.h, s_inv, n);
            let neg_a = mod_sub(0, a, n);
            let u = mod_add(neg_a, center_shift % n, n);
            (t, u)
        })
        .collect()
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel2(
    seed_curves: u64,
    seed_biased: u64,
    seed_unbiased: u64,
    seed_rho: u64,
    bit_schedule: &[u32],
    m_sigs: usize,
    bias_exp: f64,
    min_zero_msb_divisor: u64,
    rho_targets_per_curve: usize,
) -> Panel2Output {
    let mut rng_c = SplitMix64::new(seed_curves);
    let mut rng_b = SplitMix64::new(seed_biased);
    let mut rng_u = SplitMix64::new(seed_unbiased);
    let mut rng_r = SplitMix64::new(seed_rho);

    let mut rows = Vec::with_capacity(bit_schedule.len());
    let mut xs_n = Vec::with_capacity(bit_schedule.len());
    let mut ys_hnp = Vec::with_capacity(bit_schedule.len());
    let mut ys_rho = Vec::with_capacity(bit_schedule.len());

    let mut total_biased_sigs = 0usize;
    let mut total_biased_sigs_verified = 0usize;
    let mut rho_total_trials = 0usize;
    let mut rho_total_verified = 0usize;

    for (idx, &bits) in bit_schedule.iter().enumerate() {
        let curve = generate_curve(&mut rng_c, bits, "generic");
        let n = curve.order;
        let d = rng_b.next_inclusive(2, n - 2);
        let q_pt = curve.scalar_mul(d, curve.g);

        // Biased nonce bound: <= min(N / 16, floor(N^0.60)), guaranteeing >= 4 zero MSBs.
        let exp_bound = (n as f64).powf(bias_exp).floor() as u64;
        let msb_bound = n / min_zero_msb_divisor;
        let nonce_bound = exp_bound.min(msb_bound).max(2);
        let zero_msb_bits = (n as f64 / nonce_bound as f64).log2();

        let mut biased_sigs = Vec::with_capacity(m_sigs);
        while biased_sigs.len() < m_sigs {
            let h = rng_b.next_inclusive(1, n - 1);
            let k = rng_b.next_inclusive(1, nonce_bound);
            if let Some(sig) = ecdsa_sign(&curve, d, h, k) {
                biased_sigs.push(sig);
            }
        }
        let biased_sigs_verified = biased_sigs
            .iter()
            .filter(|sig| ecdsa_verify(&curve, q_pt, sig))
            .count();
        total_biased_sigs += biased_sigs.len();
        total_biased_sigs_verified += biased_sigs_verified;

        let center_shift = nonce_bound / 2;
        let hnp_rows = build_ecdsa_hnp_rows(&curve, &biased_sigs, center_shift);
        let scale = ((2 * n) / nonce_bound).max(1);

        let t0 = Instant::now();
        let b_out = solve_hnp_kannan_and_babai(&curve, q_pt, &hnp_rows, scale);
        let biased_wall_us = t0.elapsed().as_secs_f64() * 1e6;

        // Exact norm of the true planted target vector v = (s*c_0, ..., s*c_{m-1}, d, -N).
        let mut target_sq = (d as f64) * (d as f64) + (n as f64) * (n as f64);
        for sig in &biased_sigs {
            let c = (sig.k as i128) - (center_shift as i128);
            let sc = (scale as i128) * c;
            target_sq += (sc as f64) * (sc as f64);
        }
        let target_norm = target_sq.sqrt().max(1.0);
        let biased_gh_over_target = b_out.gh_lattice / target_norm;
        let biased_total_ops = b_out.kannan_swaps + b_out.kannan_ec_ops.max(1);

        // Unbiased-nonce negative control on the exact same curve and public key Q:
        let mut unbiased_sigs = Vec::with_capacity(m_sigs);
        while unbiased_sigs.len() < m_sigs {
            let h = rng_u.next_inclusive(1, n - 1);
            let k = rng_u.next_inclusive(1, n - 1);
            if let Some(sig) = ecdsa_sign(&curve, d, h, k) {
                unbiased_sigs.push(sig);
            }
        }
        let unbiased_sigs_verified = unbiased_sigs
            .iter()
            .filter(|sig| ecdsa_verify(&curve, q_pt, sig))
            .count();
        let unb_rows = build_ecdsa_hnp_rows(&curve, &unbiased_sigs, n / 2);
        let u_out = solve_hnp_kannan_and_babai(&curve, q_pt, &unb_rows, 1);
        let mut unb_target_sq = (d as f64) * (d as f64) + (n as f64) * (n as f64);
        for sig in &unbiased_sigs {
            let c = (sig.k as i128) - ((n / 2) as i128);
            unb_target_sq += (c as f64) * (c as f64);
        }
        let unbiased_gh_over_target = u_out.gh_lattice / unb_target_sq.sqrt().max(1.0);

        // Matched W=16 Pollard rho reference on the same curve:
        let mut rho_ops_sum = 0u64;
        let mut rho_wall_sum = 0.0f64;
        let mut rho_ok = 0usize;
        for _ in 0..rho_targets_per_curve {
            let tk = rng_r.next_inclusive(2, n - 2);
            let tq = curve.scalar_mul(tk, curve.g);
            let r_seed = rng_r.next_u64();
            let rt0 = Instant::now();
            let res = pollard_rho_w16(&curve, tq, r_seed);
            rho_wall_sum += rt0.elapsed().as_secs_f64() * 1e6;
            rho_ops_sum += res.ec_ops;
            rho_total_trials += 1;
            if res.verified && res.recovered == Some(tk) {
                rho_ok += 1;
                rho_total_verified += 1;
            }
        }
        let rho_mean_ec_ops = (rho_ops_sum as f64) / (rho_targets_per_curve as f64);
        let rho_mean_wall_us = rho_wall_sum / (rho_targets_per_curve as f64);

        xs_n.push((n as f64).log2());
        ys_hnp.push((biased_total_ops as f64).log2());
        ys_rho.push(rho_mean_ec_ops.log2());

        rows.push(Panel2CurveRow {
            curve_idx: idx,
            bits,
            p: curve.p,
            order: n,
            nonce_bound,
            zero_msb_bits,
            biased_sigs_verified,
            biased_recovered: b_out.verified && b_out.recovered_d == Some(d),
            biased_kannan: b_out.recovered_by_kannan,
            biased_babai: b_out.recovered_by_babai,
            biased_kannan_swaps: b_out.kannan_swaps,
            biased_ec_ops: b_out.kannan_ec_ops,
            biased_total_ops,
            biased_wall_us,
            biased_gh_over_target,
            biased_usvp_gap: b_out.usvp_gap,
            unbiased_sigs_verified,
            unbiased_recovered: u_out.verified,
            unbiased_gh_over_target,
            unbiased_v1_over_gh: u_out.v1_norm / u_out.gh_lattice,
            unbiased_usvp_gap: u_out.usvp_gap,
            rho_verified: rho_ok,
            rho_mean_ec_ops,
            rho_mean_wall_us,
        });
    }

    let (biased_ops_ols_slope, _, biased_ops_ols_se) = ols_slope(&xs_n, &ys_hnp);
    let (rho_ops_ols_slope, _, rho_ops_ols_se) = ols_slope(&xs_n, &ys_rho);

    let total_curves = rows.len();
    let biased_recovered = rows.iter().filter(|r| r.biased_recovered).count();
    let biased_kannan_recovered = rows.iter().filter(|r| r.biased_kannan).count();
    let biased_babai_recovered = rows.iter().filter(|r| r.biased_babai).count();
    let unbiased_recovered = rows.iter().filter(|r| r.unbiased_recovered).count();

    let rows_22b: Vec<&Panel2CurveRow> = rows.iter().filter(|r| r.bits == 22).collect();
    let mean_22b_rho =
        rows_22b.iter().map(|r| r.rho_mean_ec_ops).sum::<f64>() / (rows_22b.len().max(1) as f64);
    let mean_22b_hnp_ops = rows_22b
        .iter()
        .map(|r| r.biased_total_ops as f64)
        .sum::<f64>()
        / (rows_22b.len().max(1) as f64);
    let mean_22b_hnp_ec = rows_22b
        .iter()
        .map(|r| r.biased_ec_ops.max(1) as f64)
        .sum::<f64>()
        / (rows_22b.len().max(1) as f64);
    let speedup_22b_ops = mean_22b_rho / mean_22b_hnp_ops.max(1.0);
    let speedup_22b_ec_ops = mean_22b_rho / mean_22b_hnp_ec.max(1.0);

    let mean_biased_gh_over_target =
        rows.iter().map(|r| r.biased_gh_over_target).sum::<f64>() / (total_curves as f64);
    let mean_biased_usvp_gap =
        rows.iter().map(|r| r.biased_usvp_gap).sum::<f64>() / (total_curves as f64);
    let mean_unbiased_gh_over_target =
        rows.iter().map(|r| r.unbiased_gh_over_target).sum::<f64>() / (total_curves as f64);
    let mean_unbiased_v1_over_gh =
        rows.iter().map(|r| r.unbiased_v1_over_gh).sum::<f64>() / (total_curves as f64);
    let mean_unbiased_usvp_gap =
        rows.iter().map(|r| r.unbiased_usvp_gap).sum::<f64>() / (total_curves as f64);

    let dim = m_sigs + 2;
    let mem_bytes = dim * dim * (16 + 16);

    Panel2Output {
        rows,
        total_curves,
        total_biased_sigs,
        total_biased_sigs_verified,
        biased_recovered,
        biased_kannan_recovered,
        biased_babai_recovered,
        unbiased_recovered,
        rho_total_trials,
        rho_total_verified,
        biased_ops_ols_slope,
        biased_ops_ols_se,
        rho_ops_ols_slope,
        rho_ops_ols_se,
        speedup_22b_ops,
        speedup_22b_ec_ops,
        mean_biased_gh_over_target,
        mean_biased_usvp_gap,
        mean_unbiased_gh_over_target,
        mean_unbiased_v1_over_gh,
        mean_unbiased_usvp_gap,
        mem_bytes,
    }
}
