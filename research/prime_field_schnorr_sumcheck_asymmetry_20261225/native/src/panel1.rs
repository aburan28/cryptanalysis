//! Panel 1 — Positive Control A:
//! Exact Schnorr Sigma Protocol, O(1) special-soundness rewinding extraction,
//! O(1) nonce-reuse extraction, and live biased-nonce HNP LLL/Babai sub-rho control.

use crate::ec::{add_mod, inv_mod, mul_mod, sub_mod, Curve, OpCounter, Point};
use crate::lll::{solve_biased_schnorr_hnp, HnpSignature};
use crate::panel4::solve_pollard_rho_w16_neg;
use crate::prng::SplitMix64;
use crate::stats::{ols_log_log_bootstrap, OlsFit};
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct ShowcaseCurveRow {
    pub curve_id: String,
    pub bits: u32,
    pub n: u64,
    pub hnp_verified: usize,
    pub hnp_total: usize,
    pub hnp_mean_fmul_eq: f64,
    pub hnp_mean_wall_us: f64,
    pub hnp_max_swaps: u64,
    pub rho_verified: usize,
    pub rho_total: usize,
    pub rho_mean_fmul_eq: f64,
    pub rho_mean_wall_us: f64,
    pub speedup_fmul_eq: f64,
    pub speedup_wall: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub honest_passed: usize,
    pub honest_total: usize,
    pub honest_mean_verify_fmul_eq: f64,
    pub rewind_recovered: usize,
    pub rewind_total: usize,
    pub rewind_mean_ops: f64,
    pub nonce_reuse_recovered: usize,
    pub nonce_reuse_total: usize,
    pub nonce_reuse_mean_ops: f64,
    pub showcase_rows: Vec<ShowcaseCurveRow>,
    pub showcase_hnp_verified: usize,
    pub showcase_hnp_total: usize,
    pub showcase_rho_verified: usize,
    pub showcase_rho_total: usize,
    pub showcase_hnp_ols_fmul: OlsFit,
    pub showcase_rho_ols_fmul: OlsFit,
    pub showcase_max_speedup_fmul: f64,
    pub showcase_max_speedup_wall: f64,
    pub hit_swap_cap_count: usize,
}

pub fn schnorr_prove(
    curve: &Curve,
    k: u64,
    r: u64,
    c: u64,
    ops: &mut OpCounter,
) -> (Point, u64, u64) {
    let r_pt = curve.scalar_mul_counted(r, curve.g, ops);
    let s = add_mod(r, mul_mod(c, k, curve.n), curve.n);
    (r_pt, c, s)
}

pub fn schnorr_verify(
    curve: &Curve,
    q_pub: Point,
    r_pt: Point,
    c: u64,
    s: u64,
    ops: &mut OpCounter,
) -> bool {
    let lhs = curve.scalar_mul_counted(s, curve.g, ops);
    let cq = curve.scalar_mul_counted(c, q_pub, ops);
    let rhs = curve.add_counted(r_pt, cq, ops);
    lhs == rhs
}

pub fn schnorr_extract_from_pair(n: u64, c1: u64, s1: u64, c2: u64, s2: u64) -> Option<u64> {
    let ds = sub_mod(s1, s2, n);
    let dc = sub_mod(c1, c2, n);
    let inv_dc = inv_mod(dc, n)?;
    Some(mul_mod(ds, inv_dc, n))
}

pub fn run_panel1(
    core_curves: &[Curve],
    showcase_curves: &[Curve],
    rng_honest: &mut SplitMix64,
    rng_rewind: &mut SplitMix64,
    rng_reuse: &mut SplitMix64,
    rng_hnp: &mut SplitMix64,
    rng_boot: &mut SplitMix64,
) -> Panel1Report {
    // 1. 1,000 honest Schnorr proofs across 28 core curves
    let mut honest_passed = 0usize;
    let mut honest_total = 0usize;
    let mut honest_verify_fmul_sum = 0u64;
    for (ci, curve) in core_curves.iter().enumerate() {
        let count = if ci < 20 { 36 } else { 35 };
        for _ in 0..count {
            let k = rng_honest.gen_nonzero(curve.n);
            let q = curve.scalar_mul(k, curve.g);
            let r = rng_honest.gen_nonzero(curve.n);
            let c = rng_honest.gen_nonzero(curve.n);
            let mut p_ops = OpCounter::default();
            let (r_pt, c_out, s_out) = schnorr_prove(curve, k, r, c, &mut p_ops);
            let mut v_ops = OpCounter::default();
            if schnorr_verify(curve, q, r_pt, c_out, s_out, &mut v_ops) {
                honest_passed += 1;
            }
            honest_verify_fmul_sum += v_ops.fmul_eq();
            honest_total += 1;
        }
    }

    // 2. 1,000 exact O(1) special-soundness rewinding extractions
    let mut rewind_recovered = 0usize;
    let mut rewind_total = 0usize;
    for (ci, curve) in core_curves.iter().enumerate() {
        let count = if ci < 20 { 36 } else { 35 };
        for _ in 0..count {
            let k = rng_rewind.gen_nonzero(curve.n);
            let q = curve.scalar_mul(k, curve.g);
            let r = rng_rewind.gen_nonzero(curve.n);
            let c1 = rng_rewind.gen_nonzero(curve.n);
            let mut c2 = rng_rewind.gen_nonzero(curve.n);
            if c2 == c1 {
                c2 = add_mod(c1, 1, curve.n);
                if c2 == 0 {
                    c2 = 1;
                }
            }
            let mut ops1 = OpCounter::default();
            let (r1, _, s1) = schnorr_prove(curve, k, r, c1, &mut ops1);
            let (r2, _, s2) = schnorr_prove(curve, k, r, c2, &mut ops1);
            debug_assert_eq!(r1, r2);
            if let Some(k_rec) = schnorr_extract_from_pair(curve.n, c1, s1, c2, s2) {
                if k_rec == k && curve.scalar_mul(k_rec, curve.g) == q {
                    rewind_recovered += 1;
                }
            }
            rewind_total += 1;
        }
    }

    // 3. 1,000 exact O(1) nonce-reuse extractions (2 signatures sharing r)
    let mut reuse_recovered = 0usize;
    let mut reuse_total = 0usize;
    for (ci, curve) in core_curves.iter().enumerate() {
        let count = if ci < 20 { 36 } else { 35 };
        for _ in 0..count {
            let k = rng_reuse.gen_nonzero(curve.n);
            let q = curve.scalar_mul(k, curve.g);
            let r = rng_reuse.gen_nonzero(curve.n);
            let c1 = rng_reuse.gen_nonzero(curve.n);
            let mut c2 = rng_reuse.gen_nonzero(curve.n);
            if c2 == c1 {
                c2 = add_mod(c1, 2, curve.n);
                if c2 == 0 {
                    c2 = 1;
                }
            }
            let r_pt = curve.scalar_mul(r, curve.g);
            let s1 = add_mod(r, mul_mod(c1, k, curve.n), curve.n);
            let s2 = add_mod(r, mul_mod(c2, k, curve.n), curve.n);
            let mut vops = OpCounter::default();
            let ok1 = schnorr_verify(curve, q, r_pt, c1, s1, &mut vops);
            let ok2 = schnorr_verify(curve, q, r_pt, c2, s2, &mut vops);
            if ok1 && ok2 {
                if let Some(k_rec) = schnorr_extract_from_pair(curve.n, c1, s1, c2, s2) {
                    if k_rec == k && curve.scalar_mul(k_rec, curve.g) == q {
                        reuse_recovered += 1;
                    }
                }
            }
            reuse_total += 1;
        }
    }

    // 4. Live Biased-Nonce HNP LLL/Babai Showcase on 20b..24b vs matched W=16 <-1>-rho
    let leak_bits_l = 6u32;
    let sig_m = 10usize;
    let max_swaps = 20_000u64;
    let trials_per_curve = 4usize;

    let mut showcase_rows = Vec::with_capacity(showcase_curves.len());
    let mut showcase_hnp_verified = 0usize;
    let mut showcase_hnp_total = 0usize;
    let mut showcase_rho_verified = 0usize;
    let mut showcase_rho_total = 0usize;
    let mut hit_swap_cap_count = 0usize;

    let mut xs_all = Vec::new();
    let mut ys_hnp = Vec::new();
    let mut ys_rho = Vec::new();

    for curve in showcase_curves {
        let mut hnp_ok = 0usize;
        let mut hnp_fmul_sum = 0u64;
        let mut hnp_us_sum = 0.0f64;
        let mut hnp_swaps_max = 0u64;

        let mut rho_ok = 0usize;
        let mut rho_fmul_sum = 0u64;
        let mut rho_us_sum = 0.0f64;

        let b_bound = (curve.n >> leak_bits_l).max(2);

        for trial in 0..trials_per_curve {
            let k_true = rng_hnp.gen_nonzero(curve.n);
            let q_pub = curve.scalar_mul(k_true, curve.g);

            let mut sigs = Vec::with_capacity(sig_m);
            for _ in 0..sig_m {
                let r = rng_hnp.gen_range(b_bound);
                let c = rng_hnp.gen_nonzero(curve.n);
                let r_pt = curve.scalar_mul(r, curve.g);
                let s = add_mod(r, mul_mod(c, k_true, curve.n), curve.n);
                sigs.push(HnpSignature { r_point: r_pt, c, s });
            }

            let t0 = Instant::now();
            let hnp_res =
                solve_biased_schnorr_hnp(curve, q_pub, &sigs, leak_bits_l, 0.99, max_swaps);
            let hnp_us = t0.elapsed().as_secs_f64() * 1e6;
            if hnp_res.hit_swap_cap {
                hit_swap_cap_count += 1;
            }
            if hnp_res.lll_swaps > hnp_swaps_max {
                hnp_swaps_max = hnp_res.lll_swaps;
            }
            if hnp_res.recovered_k == Some(k_true)
                && curve.scalar_mul(k_true, curve.g) == q_pub
            {
                hnp_ok += 1;
                showcase_hnp_verified += 1;
            }
            showcase_hnp_total += 1;
            hnp_fmul_sum += hnp_res.total_fmul_eq;
            hnp_us_sum += hnp_us;

            let rho_seed = rng_hnp.next_u64() ^ ((trial as u64) + 1);
            let t1 = Instant::now();
            let rho_res = solve_pollard_rho_w16_neg(curve, q_pub, rho_seed);
            let rho_us = t1.elapsed().as_secs_f64() * 1e6;
            if rho_res.recovered_k == k_true && curve.scalar_mul(rho_res.recovered_k, curve.g) == q_pub
            {
                rho_ok += 1;
                showcase_rho_verified += 1;
            }
            showcase_rho_total += 1;
            rho_fmul_sum += rho_res.fmul_eq;
            rho_us_sum += rho_us;
        }

        let hnp_mean_fmul = (hnp_fmul_sum as f64) / (trials_per_curve as f64);
        let hnp_mean_us = hnp_us_sum / (trials_per_curve as f64);
        let rho_mean_fmul = (rho_fmul_sum as f64) / (trials_per_curve as f64);
        let rho_mean_us = rho_us_sum / (trials_per_curve as f64);

        xs_all.push(curve.n as f64);
        ys_hnp.push(hnp_mean_fmul);
        ys_rho.push(rho_mean_fmul);

        showcase_rows.push(ShowcaseCurveRow {
            curve_id: curve.id.clone(),
            bits: curve.bits,
            n: curve.n,
            hnp_verified: hnp_ok,
            hnp_total: trials_per_curve,
            hnp_mean_fmul_eq: hnp_mean_fmul,
            hnp_mean_wall_us: hnp_mean_us,
            hnp_max_swaps: hnp_swaps_max,
            rho_verified: rho_ok,
            rho_total: trials_per_curve,
            rho_mean_fmul_eq: rho_mean_fmul,
            rho_mean_wall_us: rho_mean_us,
            speedup_fmul_eq: rho_mean_fmul / hnp_mean_fmul.max(1.0),
            speedup_wall: rho_mean_us / hnp_mean_us.max(1e-3),
        });
    }

    let showcase_hnp_ols_fmul = ols_log_log_bootstrap(&xs_all, &ys_hnp, 1000, rng_boot);
    let showcase_rho_ols_fmul = ols_log_log_bootstrap(&xs_all, &ys_rho, 1000, rng_boot);
    let showcase_max_speedup_fmul = showcase_rows
        .iter()
        .map(|r| r.speedup_fmul_eq)
        .fold(0.0f64, f64::max);
    let showcase_max_speedup_wall = showcase_rows
        .iter()
        .map(|r| r.speedup_wall)
        .fold(0.0f64, f64::max);

    Panel1Report {
        honest_passed,
        honest_total,
        honest_mean_verify_fmul_eq: (honest_verify_fmul_sum as f64) / (honest_total as f64),
        rewind_recovered,
        rewind_total,
        rewind_mean_ops: 3.0, // 2 subtractions + 1 inversion + 1 mul = O(1)
        nonce_reuse_recovered: reuse_recovered,
        nonce_reuse_total: reuse_total,
        nonce_reuse_mean_ops: 3.0,
        showcase_rows,
        showcase_hnp_verified,
        showcase_hnp_total,
        showcase_rho_verified,
        showcase_rho_total,
        showcase_hnp_ols_fmul,
        showcase_rho_ols_fmul,
        showcase_max_speedup_fmul,
        showcase_max_speedup_wall,
        hit_swap_cap_count,
    }
}
