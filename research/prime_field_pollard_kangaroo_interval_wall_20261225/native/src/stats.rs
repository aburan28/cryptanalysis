//! Exact zero-dependency statistical routines:
//! - OLS log-log regression with deterministic bootstrap 95% CIs
//! - Exact ROC AUC (Mann-Whitney U statistic with tie handling)
//! - Miller-Madow bias-corrected discrete mutual information `MI_bc` in bits
//! - Normalized conditional entropy `H(k | obs) / log2(N)`

use crate::ec::SplitMix64;

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub r2: f64,
    pub ci_lo: f64,
    pub ci_hi: f64,
}

/// Ordinary least squares slope, intercept, and R^2 for `(x_i, y_i)`.
pub fn ols_raw(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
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

/// OLS fit with deterministic `n_boot`-resample percentile 95% CI on slope.
pub fn ols_with_bootstrap(xs: &[f64], ys: &[f64], n_boot: usize, seed: u64) -> OlsFit {
    let (slope, _intercept, r2) = ols_raw(xs, ys);
    let m = xs.len();
    let mut rng = SplitMix64::new(seed);
    let mut bx = vec![0.0; m];
    let mut by = vec![0.0; m];
    let mut slopes = Vec::with_capacity(n_boot);
    for _ in 0..n_boot {
        for i in 0..m {
            let idx = rng.next_range(m as u64) as usize;
            bx[i] = xs[idx];
            by[i] = ys[idx];
        }
        let (s, _, _) = ols_raw(&bx, &by);
        slopes.push(s);
    }
    slopes.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = ((0.025 * (n_boot as f64)).floor() as usize).min(n_boot.saturating_sub(1));
    let hi_idx = ((0.975 * (n_boot as f64)).ceil() as usize).min(n_boot.saturating_sub(1));
    OlsFit {
        slope,
        r2,
        ci_lo: slopes[lo_idx],
        ci_hi: slopes[hi_idx],
    }
}

/// Bootstrap 95% CI for the arithmetic mean of `vals`.
pub fn mean_with_bootstrap(vals: &[f64], n_boot: usize, seed: u64) -> (f64, f64, f64) {
    let m = vals.len();
    if m == 0 {
        return (0.0, 0.0, 0.0);
    }
    let mean = vals.iter().sum::<f64>() / (m as f64);
    let mut rng = SplitMix64::new(seed);
    let mut means = Vec::with_capacity(n_boot);
    for _ in 0..n_boot {
        let mut s = 0.0;
        for _ in 0..m {
            let idx = rng.next_range(m as u64) as usize;
            s += vals[idx];
        }
        means.push(s / (m as f64));
    }
    means.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = ((0.025 * (n_boot as f64)).floor() as usize).min(n_boot.saturating_sub(1));
    let hi_idx = ((0.975 * (n_boot as f64)).ceil() as usize).min(n_boot.saturating_sub(1));
    (mean, means[lo_idx], means[hi_idx])
}

/// Exact ROC AUC via Mann-Whitney U statistic with average-rank tie handling.
pub fn roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    let mut pairs: Vec<(f64, u8)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut n_pos = 0u64;
    let mut n_neg = 0u64;
    for &(_, l) in &pairs {
        if l != 0 {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }

    let mut sum_pos_ranks = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        // Average 1-based rank of indices i..j is (i + 1 + j) / 2.0
        let avg_rank = ((i + 1 + j) as f64) * 0.5;
        let mut pos_in_group = 0u64;
        for &(_, l) in &pairs[i..j] {
            if l != 0 {
                pos_in_group += 1;
            }
        }
        sum_pos_ranks += avg_rank * (pos_in_group as f64);
        i = j;
    }

    let u = sum_pos_ranks - ((n_pos as f64) * ((n_pos + 1) as f64) * 0.5);
    u / ((n_pos as f64) * (n_neg as f64))
}

/// Discrete mutual information `I(X; Y)` in bits (raw and Miller-Madow bias-corrected).
/// Returns `(mi_raw_bits, mi_bc_bits, h_y_bits, h_y_given_x_bits)`.
pub fn mutual_info_discrete(
    x_bins: &[usize],
    y_bins: &[usize],
    nx: usize,
    ny: usize,
) -> (f64, f64, f64, f64) {
    let n = x_bins.len();
    if n == 0 {
        return (0.0, 0.0, 0.0, 0.0);
    }
    let mut joint = vec![0u64; nx * ny];
    let mut cx = vec![0u64; nx];
    let mut cy = vec![0u64; ny];
    for (&xb, &yb) in x_bins.iter().zip(y_bins.iter()) {
        joint[xb * ny + yb] += 1;
        cx[xb] += 1;
        cy[yb] += 1;
    }
    let nf = n as f64;
    let mut h_x = 0.0;
    let mut active_x = 0usize;
    for &c in &cx {
        if c > 0 {
            active_x += 1;
            let p = (c as f64) / nf;
            h_x -= p * p.log2();
        }
    }
    let mut h_y = 0.0;
    let mut active_y = 0usize;
    for &c in &cy {
        if c > 0 {
            active_y += 1;
            let p = (c as f64) / nf;
            h_y -= p * p.log2();
        }
    }
    let mut h_xy = 0.0;
    let mut active_xy = 0usize;
    for &c in &joint {
        if c > 0 {
            active_xy += 1;
            let p = (c as f64) / nf;
            h_xy -= p * p.log2();
        }
    }
    let mi_raw = (h_x + h_y - h_xy).max(0.0);
    // Miller-Madow bias correction: (|XY| - |X| - |Y| + 1) / (2 * N * ln 2)
    let df = (active_xy as isize) - (active_x as isize) - (active_y as isize) + 1;
    let bias = if df > 0 {
        (df as f64) / (2.0 * nf * std::f64::consts::LN_2)
    } else {
        0.0
    };
    let mi_bc = (mi_raw - bias).max(0.0);
    let h_y_given_x = (h_y - mi_bc).max(0.0);
    (mi_raw, mi_bc, h_y, h_y_given_x)
}
