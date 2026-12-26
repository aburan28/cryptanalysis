//! Exact OLS log-log scaling, 1,000-resample deterministic bootstrap 95% CIs,
//! binary ROC AUC, and Miller-Madow bias-corrected mutual information MI_bc.

use crate::field::SplitMix64;

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub n: usize,
}

fn ols_raw(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0, 0.0);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    if sxx <= 1e-18 {
        return (0.0, my, 0.0);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let r2 = if syy <= 1e-18 {
        1.0
    } else {
        (sxy * sxy) / (sxx * syy)
    };
    (slope, intercept, r2)
}

pub fn ols_log2_with_bootstrap(
    xs_raw: &[f64],
    ys_raw: &[f64],
    resamples: usize,
    seed: u64,
) -> OlsFit {
    let xs: Vec<f64> = xs_raw.iter().map(|&v| v.max(1.0).log2()).collect();
    let ys: Vec<f64> = ys_raw.iter().map(|&v| v.max(1.0).log2()).collect();
    let (slope, intercept, r2) = ols_raw(&xs, &ys);

    let mut rng = SplitMix64::new(seed);
    let n = xs.len();
    let mut boot_slopes = Vec::with_capacity(resamples);
    let mut bx = vec![0.0; n];
    let mut by = vec![0.0; n];
    for _ in 0..resamples {
        for i in 0..n {
            let idx = rng.gen_range(n as u64) as usize;
            bx[i] = xs[idx];
            by[i] = ys[idx];
        }
        let (s, _, _) = ols_raw(&bx, &by);
        boot_slopes.push(s);
    }
    boot_slopes.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = ((resamples as f64) * 0.025).floor() as usize;
    let hi_idx = (((resamples as f64) * 0.975).ceil() as usize).min(resamples - 1);
    OlsFit {
        slope,
        intercept,
        r2,
        ci_low: boot_slopes[lo_idx],
        ci_high: boot_slopes[hi_idx],
        n,
    }
}

/// Computes exact binary ROC AUC from `(score, label)` pairs (handling ties with mid-ranks).
pub fn binary_roc_auc(scores_and_labels: &[(f64, bool)]) -> f64 {
    let mut pairs = scores_and_labels.to_vec();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = pairs.iter().filter(|&&(_, y)| y).count() as f64;
    let n_neg = (pairs.len() as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        // 1-indexed average rank for ties [i, j)
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        for &(_, y) in &pairs[i..j] {
            if y {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) * 0.5) / (n_pos * n_neg)
}

/// Computes Miller-Madow bias-corrected mutual information MI_bc (in bits) on a 2x2 binary table.
pub fn binary_mi_miller_madow_bits(counts: [[u64; 2]; 2]) -> f64 {
    let total = (counts[0][0] + counts[0][1] + counts[1][0] + counts[1][1]) as f64;
    if total <= 0.0 {
        return 0.0;
    }
    let row = [
        (counts[0][0] + counts[0][1]) as f64,
        (counts[1][0] + counts[1][1]) as f64,
    ];
    let col = [
        (counts[0][0] + counts[1][0]) as f64,
        (counts[0][1] + counts[1][1]) as f64,
    ];
    let mut mi_raw = 0.0;
    for r in 0..2 {
        for c in 0..2 {
            let n_rc = counts[r][c] as f64;
            if n_rc > 0.0 && row[r] > 0.0 && col[c] > 0.0 {
                let p_rc = n_rc / total;
                let p_r = row[r] / total;
                let p_c = col[c] / total;
                mi_raw += p_rc * (p_rc / (p_r * p_c)).log2();
            }
        }
    }
    // Miller-Madow bias correction for 2x2 table: (2-1)*(2-1) / (2 * N * ln 2)
    let bias = 1.0 / (2.0 * total * std::f64::consts::LN_2);
    (mi_raw - bias).max(0.0)
}
