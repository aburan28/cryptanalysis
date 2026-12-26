//! Panel 1 (Positive Control A): Exact VP vs VNP separation over F_p
//! O(n^3) Gaussian Det(A) vs O(n 2^n) Gray-code Ryser Perm(A).

use std::time::Instant;

use crate::fp::{
    det_gaussian_f2, det_gaussian_fp, mul_mod, perm_ryser_direct_fp, perm_ryser_gray_fp,
    SplitMix64,
};
use crate::stats::{ols_fit, OlsFit};

#[derive(Clone, Debug)]
pub struct Panel1DimRow {
    pub n: usize,
    pub jn_det: u64,
    pub jn_perm: u64,
    pub n_factorial_mod_p: u64,
    pub jn_identity_ok: bool,
    pub diag_identity_ok: bool,
    pub f2_trials: usize,
    pub f2_matches: usize,
    pub direct_ryser_checked: bool,
    pub direct_ryser_match: bool,
    pub direct_ryser_ops: u64,
    pub random_trials: usize,
    pub det_mean_fmul: f64,
    pub det_mean_total_ops: f64,
    pub det_mean_us: f64,
    pub perm_mean_fmul: f64,
    pub perm_mean_total_ops: f64,
    pub perm_mean_us: f64,
    pub perm_over_det_fmul_ratio: f64,
    pub perm_over_det_ops_ratio: f64,
    pub direct_over_det_ops_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub prime_p: u64,
    pub rows: Vec<Panel1DimRow>,
    pub total_f2_trials: usize,
    pub total_f2_matches: usize,
    pub all_jn_ok: bool,
    pub all_diag_ok: bool,
    pub all_direct_match: bool,
    pub det_poly_ols_log_n: OlsFit,
    pub perm_exp_ols_core_n: OlsFit,
    pub perm_exp_ols_all_n: OlsFit,
    pub perm_exp_ols_tail_n: OlsFit,
    pub ratio_n14_gray_fmul: f64,
    pub ratio_n14_direct_ops: f64,
    pub ratio_n18_gray_fmul: f64,
}

fn factorial_mod(n: usize, p: u64) -> u64 {
    let mut acc = 1u64;
    for k in 2..=(n as u64) {
        acc = mul_mod(acc, k, p);
    }
    acc
}

pub fn run_panel1(
    prime_p: u64,
    dims: &[usize],
    seed_fp: u64,
    seed_f2: u64,
) -> Panel1Output {
    let mut rng_fp = SplitMix64::new(seed_fp);
    let mut rng_f2 = SplitMix64::new(seed_f2);

    let mut rows = Vec::with_capacity(dims.len());
    let mut total_f2_trials = 0usize;
    let mut total_f2_matches = 0usize;
    let mut all_jn_ok = true;
    let mut all_diag_ok = true;
    let mut all_direct_match = true;

    for &n in dims {
        // 1. All-ones matrix J_n: Det(J_n) = 0 (n >= 2), Perm(J_n) = n! mod p
        let jn = vec![vec![1u64; n]; n];
        let (jn_det, _) = det_gaussian_fp(&jn, prime_p);
        let (jn_perm, _) = perm_ryser_gray_fp(&jn, prime_p);
        let n_fact = factorial_mod(n, prime_p);
        let jn_ok = (n < 2 || jn_det == 0) && jn_perm == n_fact;
        all_jn_ok &= jn_ok;

        // 2. Random diagonal matrix D_n: Det(D_n) == Perm(D_n) == prod d_i mod p
        let mut diag = vec![vec![0u64; n]; n];
        let mut expected_diag = 1u64;
        for (i, row) in diag.iter_mut().enumerate() {
            let d = 1 + rng_fp.gen_range(prime_p - 1);
            row[i] = d;
            expected_diag = mul_mod(expected_diag, d, prime_p);
        }
        let (diag_det, _) = det_gaussian_fp(&diag, prime_p);
        let (diag_perm, _) = perm_ryser_gray_fp(&diag, prime_p);
        let diag_ok = diag_det == expected_diag && diag_perm == expected_diag;
        all_diag_ok &= diag_ok;

        // 3. F_2 parity check: Det_F2(A) == Perm_Fp(A) mod 2 (exact since n! < 2^61-1)
        let f2_trials = if n <= 12 { 10 } else if n == 14 { 6 } else { 2 };
        let mut f2_matches = 0usize;
        for _ in 0..f2_trials {
            let mut m_f2 = vec![vec![0u8; n]; n];
            let mut m_fp = vec![vec![0u64; n]; n];
            for i in 0..n {
                for j in 0..n {
                    let bit = (rng_f2.next_u64() & 1) as u8;
                    m_f2[i][j] = bit;
                    m_fp[i][j] = bit as u64;
                }
            }
            let d2 = det_gaussian_f2(&m_f2);
            let (p_fp, _) = perm_ryser_gray_fp(&m_fp, prime_p);
            if d2 == (p_fp & 1) as u8 {
                f2_matches += 1;
            }
        }
        total_f2_trials += f2_trials;
        total_f2_matches += f2_matches;

        // 4. Random F_p matrices: exact fmul, total_ops, and wall-time comparison
        let rand_trials = if n <= 12 { 4 } else if n == 14 { 3 } else { 1 };
        let mut det_fmul_sum = 0.0;
        let mut det_ops_sum = 0.0;
        let mut det_us_sum = 0.0;
        let mut perm_fmul_sum = 0.0;
        let mut perm_ops_sum = 0.0;
        let mut perm_us_sum = 0.0;
        let mut direct_checked = false;
        let mut direct_match = true;
        let mut direct_ops = 0u64;

        for t in 0..rand_trials {
            let mut mat = vec![vec![0u64; n]; n];
            for row in &mut mat {
                for cell in row.iter_mut() {
                    *cell = 1 + rng_fp.gen_range(prime_p - 1);
                }
            }
            let t0 = Instant::now();
            let (_, det_ops) = det_gaussian_fp(&mat, prime_p);
            let det_us = t0.elapsed().as_secs_f64() * 1e6;

            let t1 = Instant::now();
            let (perm_val, perm_ops) = perm_ryser_gray_fp(&mat, prime_p);
            let perm_us = t1.elapsed().as_secs_f64() * 1e6;

            det_fmul_sum += det_ops.fmul as f64;
            det_ops_sum += det_ops.total_field() as f64;
            det_us_sum += det_us;
            perm_fmul_sum += perm_ops.fmul as f64;
            perm_ops_sum += perm_ops.total_field() as f64;
            perm_us_sum += perm_us;

            if t == 0 && n <= 14 {
                direct_checked = true;
                let (d_val, d_ops) = perm_ryser_direct_fp(&mat, prime_p);
                direct_match = d_val == perm_val;
                all_direct_match &= direct_match;
                direct_ops = d_ops.total_field();
            }
        }

        let rt = rand_trials as f64;
        let det_mean_fmul = det_fmul_sum / rt;
        let det_mean_total_ops = det_ops_sum / rt;
        let perm_mean_fmul = perm_fmul_sum / rt;
        let perm_mean_total_ops = perm_ops_sum / rt;
        let perm_over_det_fmul_ratio = perm_mean_fmul / det_mean_fmul.max(1.0);
        let perm_over_det_ops_ratio = perm_mean_total_ops / det_mean_total_ops.max(1.0);
        let direct_over_det_ops_ratio = if direct_checked {
            (direct_ops as f64) / det_mean_total_ops.max(1.0)
        } else {
            0.0
        };

        rows.push(Panel1DimRow {
            n,
            jn_det,
            jn_perm,
            n_factorial_mod_p: n_fact,
            jn_identity_ok: jn_ok,
            diag_identity_ok: diag_ok,
            f2_trials,
            f2_matches,
            direct_ryser_checked: direct_checked,
            direct_ryser_match: direct_match,
            direct_ryser_ops: direct_ops,
            random_trials: rand_trials,
            det_mean_fmul,
            det_mean_total_ops,
            det_mean_us: det_us_sum / rt,
            perm_mean_fmul,
            perm_mean_total_ops,
            perm_mean_us: perm_us_sum / rt,
            perm_over_det_fmul_ratio,
            perm_over_det_ops_ratio,
            direct_over_det_ops_ratio,
        });
    }

    // OLS for Det: log2(fmul) vs log2(n) for n >= 4 (should be ~ 3.0)
    let det_xs: Vec<f64> = rows.iter().filter(|r| r.n >= 4).map(|r| (r.n as f64).log2()).collect();
    let det_ys: Vec<f64> = rows.iter().filter(|r| r.n >= 4).map(|r| r.det_mean_fmul.log2()).collect();
    let det_poly_ols_log_n = ols_fit(&det_xs, &det_ys);

    // OLS for Perm: log2(fmul) vs n (exponential base ~ 2^n -> slope ~ 1.0)
    let core_xs: Vec<f64> = rows.iter().filter(|r| r.n <= 14).map(|r| r.n as f64).collect();
    let core_ys: Vec<f64> = rows.iter().filter(|r| r.n <= 14).map(|r| r.perm_mean_fmul.log2()).collect();
    let perm_exp_ols_core_n = ols_fit(&core_xs, &core_ys);

    let all_xs: Vec<f64> = rows.iter().map(|r| r.n as f64).collect();
    let all_ys: Vec<f64> = rows.iter().map(|r| r.perm_mean_fmul.log2()).collect();
    let perm_exp_ols_all_n = ols_fit(&all_xs, &all_ys);

    let tail_xs: Vec<f64> = rows.iter().filter(|r| r.n >= 8).map(|r| r.n as f64).collect();
    let tail_ys: Vec<f64> = rows.iter().filter(|r| r.n >= 8).map(|r| r.perm_mean_fmul.log2()).collect();
    let perm_exp_ols_tail_n = ols_fit(&tail_xs, &tail_ys);

    let ratio_n14_gray_fmul = rows.iter().find(|r| r.n == 14).map(|r| r.perm_over_det_fmul_ratio).unwrap_or(0.0);
    let ratio_n14_direct_ops = rows.iter().find(|r| r.n == 14).map(|r| r.direct_over_det_ops_ratio).unwrap_or(0.0);
    let ratio_n18_gray_fmul = rows.iter().find(|r| r.n == 18).map(|r| r.perm_over_det_fmul_ratio).unwrap_or(0.0);

    Panel1Output {
        prime_p,
        rows,
        total_f2_trials,
        total_f2_matches,
        all_jn_ok,
        all_diag_ok,
        all_direct_match,
        det_poly_ols_log_n,
        perm_exp_ols_core_n,
        perm_exp_ols_all_n,
        perm_exp_ols_tail_n,
        ratio_n14_gray_fmul,
        ratio_n14_direct_ops,
        ratio_n18_gray_fmul,
    }
}
