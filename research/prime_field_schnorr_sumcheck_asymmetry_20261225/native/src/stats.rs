//! Exact statistical primitives: OLS log-log slope, bootstrap 95% CI, Mann–Whitney U AUC,
//! Miller–Madow bias-corrected mutual information MI_bc, and Pearson chi^2/df.

use crate::prng::SplitMix64;

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r_squared: f64,
    pub ci_low: f64,
    pub ci_high: f64,
}

pub fn ols_log_log(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    assert!(n >= 2.0);
    let lx: Vec<f64> = xs.iter().map(|&x| x.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|&y| y.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..xs.len() {
        let dx = lx[i] - mx;
        let dy = ly[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 1e-18 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let r2 = if sxx > 1e-18 && syy > 1e-18 {
        (sxy * sxy) / (sxx * syy)
    } else {
        0.0
    };
    (slope, intercept, r2)
}

pub fn ols_log_log_bootstrap(
    xs: &[f64],
    ys: &[f64],
    resamples: usize,
    rng: &mut SplitMix64,
) -> OlsFit {
    let (slope, intercept, r_squared) = ols_log_log(xs, ys);
    let n = xs.len();
    let mut slopes = Vec::with_capacity(resamples);
    let mut bx = vec![0.0; n];
    let mut by = vec![0.0; n];
    for _ in 0..resamples {
        for i in 0..n {
            let idx = rng.gen_range(n as u64) as usize;
            bx[i] = xs[idx];
            by[i] = ys[idx];
        }
        let (s, _, _) = ols_log_log(&bx, &by);
        if s.is_finite() {
            slopes.push(s);
        }
    }
    slopes.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = ((slopes.len() as f64) * 0.025).floor() as usize;
    let hi_idx = (((slopes.len() as f64) * 0.975).ceil() as usize).min(slopes.len() - 1);
    OlsFit {
        slope,
        intercept,
        r_squared,
        ci_low: slopes[lo_idx],
        ci_high: slopes[hi_idx],
    }
}

/// Exact Mann–Whitney U ROC-AUC with average-rank tie handling in `O((n+m) log(n+m))`.
pub fn roc_auc(pos: &[f64], neg: &[f64]) -> f64 {
    let n_pos = pos.len();
    let n_neg = neg.len();
    assert!(n_pos > 0 && n_neg > 0);
    let mut all: Vec<(f64, bool)> = Vec::with_capacity(n_pos + n_neg);
    for &v in pos {
        all.push((v, true));
    }
    for &v in neg {
        all.push((v, false));
    }
    all.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < all.len() {
        let mut j = i + 1;
        while j < all.len() && (all[j].0 - all[i].0).abs() <= 1e-15 {
            j += 1;
        }
        // Average 1-based rank for indices i..j
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for item in &all[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - ((n_pos * (n_pos + 1)) as f64) * 0.5;
    u / ((n_pos as f64) * (n_neg as f64))
}

/// Miller–Madow bias-corrected mutual information `MI_bc(X; Y)` in bits on `bins x bins` grid.
pub fn mutual_info_bc(xs: &[usize], ys: &[usize], bins: usize) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let m = xs.len() as f64;
    if m <= 1.0 {
        return 0.0;
    }
    let mut joint = vec![0usize; bins * bins];
    let mut cx = vec![0usize; bins];
    let mut cy = vec![0usize; bins];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let xb = x.min(bins - 1);
        let yb = y.min(bins - 1);
        joint[xb * bins + yb] += 1;
        cx[xb] += 1;
        cy[yb] += 1;
    }
    let mut mi_nats = 0.0f64;
    let mut nonzero_joint = 0usize;
    for xb in 0..bins {
        if cx[xb] == 0 {
            continue;
        }
        for yb in 0..bins {
            let c = joint[xb * bins + yb];
            if c == 0 {
                continue;
            }
            nonzero_joint += 1;
            let p_xy = (c as f64) / m;
            let p_x = (cx[xb] as f64) / m;
            let p_y = (cy[yb] as f64) / m;
            mi_nats += p_xy * (p_xy / (p_x * p_y)).ln();
        }
    }
    let nx = cx.iter().filter(|&&c| c > 0).count();
    let ny = cy.iter().filter(|&&c| c > 0).count();
    let dof = (nonzero_joint as isize - nx as isize - ny as isize + 1).max(0) as f64;
    let bias_nats = dof / (2.0 * m);
    ((mi_nats - bias_nats).max(0.0)) / std::f64::consts::LN_2
}

/// Pearson chi-square / df against uniform over `bins` buckets.
pub fn chi2_per_df_uniform(counts: &[usize]) -> f64 {
    let k = counts.len();
    assert!(k >= 2);
    let total: usize = counts.iter().sum();
    let expected = (total as f64) / (k as f64);
    let chi2: f64 = counts
        .iter()
        .map(|&c| {
            let d = (c as f64) - expected;
            (d * d) / expected
        })
        .sum();
    chi2 / ((k - 1) as f64)
}
